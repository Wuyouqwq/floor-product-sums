# Multiplicity of the candidate minimum from row 12 to row 999

Let $C(k)=\binom{k}{2}$, $M=C(k)+j$, $1\le j\le k$, and assume
```math
12\le k\le999,\qquad 0\lt c\lt \min(1/20,1.91/k).
```
Minimize the normalized sum among the [candidate lists](one-table.md#1-candidate-rule)
scoring at least $M$. Count lists up to permutation and deletion of
zeros. Write $A$ for the number of minimizing lists and $E$ for the
number of these scoring exactly $M$.

**Theorem.** The sharp bounds in this range are
```math
A\le10,\qquad E\le6,\qquad A=E\ \Longrightarrow\ A\le5.
```
The last bound applies in particular if the minimum rises at $M+1$.
Each bound is sharp even when restricted to $200\le k\le999$, and
also on $12\le k\le199$. At most two of the price tests below can
attain the minimum, including ties between different stable choices.

By [the all-target theorem](../all-targets.md), every minimizing
list belongs to this class. The same bounds are therefore sharp
for the unrestricted problem on these rows.

## 1. Reduction to a finite list of comparisons

Use [the selection rule](selection-middle.md) with the corrections
at $67,213,1894,1895$. An integer test includes **all** longest
qualifying partitions, given by [longest.py](longest.py) and
[its proof](longest-ties.md). For label 1 use the
[stable offsets](../stable-formula.md) $P,T$ if $j=1$ and $U,V,1$
if $j=2$. Indeed $`P<1`$ here. For $j\ge3$ take just the pure ones.
Include the extra list at 213. Every fixed test scores $M$ except
that $A_6$ scores $H_2(p)+3$. The pure ones score $C(k+1)$.

At $M=122$ remove both $A_5$ and $E_{4,0}$. Each represents
$`4Q_2+5Q_5`$ and a feasible row 3 list of score 126 is strictly cheaper.
In fact, with $Q_i=\sqrt{(i-c)/(1-c)}$,
```math
9Q_3+2/Q_3 \lt  29Q_3/3 \lt  16.75+5.88c
\lt  16.83+5.88c \lt  4Q_2+5Q_5 .
```
For the middle estimates square the bounds
$1+(i-1)c/(2i)\le Q_i/\sqrt i\le1+(i-1)c/(2i(1-c))$.

If only integer tests and pure ones occur, group consecutive targets
starting at $M$ through the smallest score $N$ of **any** returned
list, including the pure ones. All tests keep the same lists through
$N$. An earlier index or a longer partition that missed $M$ still
misses the new target, and every retained list still qualifies.
For the exceptional indices take singletons throughout $k=21$.
The pair $1894,1895$ follows $C(62)+2$, which is a singleton, and
at $1896$ the skipped $A_6$ no longer qualifies. The same integer
test thus continues as long as all its lists qualify. Target 67 is
already a singleton. Use $N=M$ whenever any other test is present.
Only the last target of a group can have an exact hit.

For integer tests and pure ones write
```math
Y(d,p,n)=\frac{p-nc}{\sqrt{(d-c)(1-c)}},
\qquad (d,p,n)=(1,k+1,k+1)\ \text{for pure ones}.
```
Drop a test if another is strictly cheaper throughout the interval.
For example, `compare` uses the sign of
```math
(p-nc)^2(e-c)-(q-mc)^2(d-c).
```
For a polynomial $G$ of degree at most $r$ and $\alpha/\beta= \min(1/20,1.91/k)$, substitute
```math
c=\frac{\alpha t}{\beta(1+t)},\qquad t\gt 0,
\qquad \widetilde G(t)=[\beta(1+t)]^r G(c).
```
When the coefficients of $\widetilde G$ have the same weak sign
and at least one is nonzero, $G$ has strict sign on this open
interval. We use $r=3$ for `compare`. The constant term is nonzero
because the integer tests have distinct squarefree labels.

## 2. Excluding triples and counting pairs

For the remaining tests use the original price
$(\sqrt L+\sqrt R)/\sqrt D$, obtained by multiplying the normalized
price by $\sqrt{1-c}$. The [polynomial formulas](irrational-thousand.md)
are supplemented below for $P,U$ and the extra list at 213. The code
uses `a,b` for the offsets $P,U$, `P` for pure ones, and `X` for 213.
The square $Z$ of this price satisfies
```math
(DZ-L-R)^2-4LR=0.
```
If $R=0$ use the linear equation $DZ=L$. For a triple of tests $x,y,z$
use such a linear equation first if available. A common price requires
a common zero of the two elimination polynomials for $(x,y)$ and
$(x,z)$. With a linear first equation we substitute directly. For
quadratics with coefficients $(a,b,c')$ and $(d,e,f)$ in descending
order the resultant is
```math
(af-c'd)^2-(ae-bd)(bf-c'e).
```
Take the primitive polynomial gcd and apply the sign test above.
Only one triple survives, at target 212. It consists of pure ones,
the stable choice $V$, and the integer test $(d,p,n)=(5,49,17)$.
The gcd is $65c-1$. At $c=1/65$ all three normalized prices equal 22,
while [the label 4 list](sixty-five.md) costs
$`8Q_4+3h_4+2/h_4<21.942`$ with $`h_4=Q_3^2/Q_4`$.
This excludes every triple from the minimum.

Count all singletons and pairs of surviving tests, allowing
overcounting if two tests give the same list. For $A$ count all
their lists. For $E$ count those of score $N$ at the last target.
The condition $A=E$ holds for the union exactly when every list
scores $N$. There are only two apparent violations.

* At $M=234357$, rows 3 and 6 together give seven exact hits.
  The integer tests in rows $2,3,6$ have $(p,n)$ equal to
  $(970,505),(1188,424),(1680,285)$ respectively. Row 3 cannot win.
  For $c\le10^{-4}$ its comparison against row 6 gives
  $`864-1760688c+884805c^2-98551c^3>0`$.
  For $`10^{-4}\le c<1/20`$ the comparison of row 2 against row 3
  gives $`12-453808c+377799c^2-75249c^3<0`$.
* At $M=308581$, rows 2 and 7 together give six hits, all exact.
  The $A_3$ test with $p=1112$ costs less than the row 7 integer
  test with $p=2082$ at zero, since
  $`551\sqrt2+17/\sqrt5<786.84<786.92<2082/\sqrt7`$.
  The last assertion in the certificate excludes equality throughout
  $`0<c<1/20`$, so row 7 cannot win.

## 3. Exact certificate

Use the definitions in the Python block of
[the polynomial check](irrational-thousand.md) up to and including
`formula`, stopping before `count = poles = 0`. Append the following
code and run in this directory with assertions enabled. Each output
row gives the number of groups, the number of triples checked and
the numbers of apparent violations for $E$ and for $A=E$ respectively.

~~~python
from math import comb

def extra(M,d,p,w):
    if w=='a':
        return mul((p-2)**2,u[1]),[1],mul(4,u[2])
    if w=='b':
        return mul((p-4)**2,u[1],u[2]),u[2],sq([7,-3])
    if w=='X':
        a,b,c = u[3],u[5],u[7]
        return sq(add(mul(7,a,b),mul(4,a,c),mul(b,c))),mul(a,b,c),[0]
    return formula(M,d,p,w)

def offers(M):
    for d,p,w in rows(M):
        if (d==6 and M==67) or (d==2 and M in (213,1894,1895)):
            p,w = p+1,'I'
        if w=='T':
            yield 1,p,'a'
        if w=='V':
            yield 1,p,'b'
            yield 1,p,'P'
        if M!=122 or d not in (2,5):
            yield d,p,w
    if M==213:
        yield 0,0,'X'

def score(v):
    return sum(m*(n-(i==j))*(i*j//len(v)) for i,m in enumerate(v,1)
               for j,n in enumerate(v,1))//2

def compare(x,y,A,B):
    d,p,n = x
    e,q,m = y
    a = (p*p*e-q*q*d)*B**3
    b = (q*q-p*p+2*q*m*d-2*p*n*e)*A*B*B
    c = (n*n*e-m*m*d+2*p*n-2*q*m)*A*A*B
    t = (m*m-n*n)*A*A*A
    v = (a,3*a+b,3*a+2*b+c,a+b+c+t)
    assert a
    return 1 if min(v)>=0 else -1 if max(v)<=0 else 0

def quad(x):
    a,b,c = x
    return sq(b),mul(-2,b,add(a,c)),sq(add(a,mul(-1,c)))

def resultant(x,y):
    if x[2]==[0]:
        return equation(x,y)
    a,b,c = quad(x)
    d,e,f = quad(y)
    def det(a,b,c,d):
        return add(mul(a,d),mul(-1,b,c))
    return add(sq(det(a,c,d,f)),mul(-1,det(a,b,d,e),det(b,c,e,f)))

def strict(g,A,B):
    if not g:
        return False
    n = len(g)-1
    v = [sum(g[i]*A**i*B**(n-i)*comb(n-i,j-i)
             for i in range(j+1)) for j in range(n+1)]
    return min(v)>=0 or max(v)<=0

def check(lo,hi):
    counts = [0]*4
    for k in range(lo,hi):
        A,B = (1,20) if k<=38 else (191,100*k)
        M,C = k*(k-1)//2+1,k*(k+1)//2
        while M<=C:
            counts[0] += 1
            end = M if k==21 else C
            X,S = {},{}
            for d,p,w in offers(M):
                x = d,p,w
                if w=='I':
                    V = longest(d,p,M)
                    S[x] = [score(v) for v in V]
                    end = min(end,min(S[x]))
                    X[x] = d,p,sum(V[0])
                elif w=='P':
                    X[x],S[x] = (1,k+1,k+1),[C]
                else:
                    end = M
                    hit = H(d,p)+3 if w=='A6' else M
                    S[x] = [hit]
            assert end>=M
            left = set(S)
            for x,y in combinations(X,2):
                if x not in left or y not in left:
                    continue
                s = compare(X[x],X[y],A,B)
                if s:
                    left.remove(x if s>0 else y)
            for size in (1,2):
                for J in combinations(sorted(left),size):
                    D = tuple(x[0] for x in J)
                    a = sum(len(S[x]) for x in J)
                    e = sum(S[x].count(end) for x in J)
                    assert a<=10
                    if e>6:
                        assert (end,D)==(234357,(3,6))
                        counts[2] += 1
                    if e==a and a>5:
                        assert (end,D)==(308581,(2,7))
                        counts[3] += 1
            if len(left)>=3:
                F = {x:extra(M,*x) for x in left}
                for J in combinations(sorted(left),3):
                    counts[1] += 1
                    x,y,z = sorted((F[v] for v in J),key=lambda r:r[2]!=[0])
                    g = pgcd(resultant(x,y),resultant(x,z))
                    if not strict(g,A,B):
                        assert M==212 and g==[-1,65]
                        assert tuple(v[2] for v in J)==('P','V','I')
            M = end+1
    print(counts)

check(12,200)
check(200,1000)
M = 308581
a,b = formula(M,7,2082,'I'),formula(M,2,1112,'A3')
assert strict(equation(a,b),1,20)

~~~

The output is

~~~
[14314, 5990, 0, 0]
[199989, 35132, 1, 1]
~~~

## 4. Attainment

Each target below uses pure ones and the five integer tests in
order $d=2,3,5,6,7$. Here are their $(p,n)$ from `longest`.

| $M$ | $k$ | 2 | 3 | 5 | 6 | 7 |
|---:|---:|---:|---:|---:|---:|---:|
| 70531 | 376 | 533,282 | 653,241 | 843,195 | 923,158 | 998,176 |
| 193168 | 622 | 881,461 | 1079,389 | 1393,313 | 1526,286 | 1648,240 |
| 15263 | 175 | 249,135 | 305,117 | 394,98 | 431,76 | 466,82 |
| 15765 | 178 | 253,137 | 310,120 | 400,96 | 438,78 | 474,90 |
| 1900 | 62 | 89,51 | 109,45 | 141,41 | 154,29 | 167,35 |

In each bracket $`[a,b]`$ in the next table, the difference of the
two displayed prices in the indicated order is negative at $a$ and
positive at $b$. Choose any root in the bracket. A singleton instead
specifies $c$ directly. The price bounds hold throughout the bracket.
They follow by squaring, using
```math
\frac{p-nb}{\sqrt{(d-a)(1-a)}}\le Y(d,p,n)
\le\frac{p-na}{\sqrt{(d-b)(1-b)}}
```
for $`d>1`$ and the constant $k+1$ for pure ones.

| $M$ | $`10^7[a,b]`$ | Winners | Winning prices below | Others above | $(A,E)$ |
|---:|---:|:---|---:|---:|:---|
| 70531 | $`[10367,10368]`$ | 6, 2 | 376.975 | 376.99 | $(10,6)$ |
| 193168 | $10$ | 7 | 622.89 | 622.96 | $(5,5)$ |
| 15263 | $`[6278,6279]`$ | 6, 1 | 176.001 | 176.09 | $(10,5)$ |
| 15765 | $10$ | 6 | 178.82 | 178.88 | $(8,6)$ |
| 1900 | $`[45311,45312]`$ | 6, 2 | 62.984 | 62.99 | $(5,5)$ |

For the counts apply `score` to each output of `longest` at the
winning indices. In row 6 at both 70531 and 15263 the excess scores
are $0,0,0,0,0,1,1,1,2$. At 15765 they are $0,0,0,0,0,0,1,3$.
All four row 6 lists at 1900 and all five row 7 lists at 193168
are exact. Each winning row 2 list is exact. In the two-label cases
each row 6 list contains $Q_6$, so no lists have been counted twice.
The two cases with five exact hits and no overshoot are interior
targets of their respective $k$ intervals, so the candidate minimum
strictly increases at the next target.
