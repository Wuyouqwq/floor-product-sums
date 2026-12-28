# Selecting the winning labels on rows 12 to 999

Let $M=C(k)+j$, $1\le j\le k$, and
```math
12\le k\le999,\qquad 0\lt c\lt \min(1/20,1.91/k).
```
This note treats the minimum **within the candidate class** of
[one table](one-table.md), §1. It makes no assumption about coverage
of unrestricted minimizers. Use normalized prices, $a_i=(i-c)/(1-c)$,
$`Q_i=\sqrt{a_i}`$.

**Proposition.** The following modifications of the
[seven-row rule](../seven-rows.md), §1, retain every winning list.

* Use the full [stable choices](../stable-formula.md) at label 1.
  For $j=1,2$ add $\min(1,P,T)$ and $\min(1,U,V)$ respectively to
  $k$, retaining equal choices. Otherwise use $k+1$.
* Use the first qualifying index and the printed order at each index.
  Skip tails requiring a negative number of main entries.
  There are precisely three target exceptions to the first-index
  rule, all at label 2. For them **always** replace the earlier
  $A_6$ by the integer test at the next index.

| $k$ | $M$ | Later index | Selected list | Score |
|---:|---:|---:|---|---:|
| 21 | 213 | 31 | $`12Q_2+7/Q_2`$ | 216 |
| 62 | 1894, 1895 | 89 | $`38Q_2+13/Q_2`$ | 1900 |

* Add the [three-group list](../tailopt/small-shift-continuation.md)
  only for $M=213$. Retain every label attaining the least price and
  every [longest qualifying partition](longest-ties.md) at a winning
  integer test.

Thus the last exception is $M=1895$ in row 62. At $c=3/500$ both
targets in this row select the later integer list strictly ahead of
every other label. The analogous example at 213 uses $c=1/50$.
Outside label 1, each index and tail can be chosen from $M$ alone. The conclusion extends
to $k\ge1000$ by [the later comparison](switch-thousand.md).

## 1. The fixed tests

The 28 fixed tails retain their labels, bonuses and strict cost order
within each residue through $c=1/20$. Here are details supporting use
of the printed table.

For $A,E$ the mixed product $`Q_2Q_5`$ scores three. The low $`a_2/Q_5`$
scores one against $Q_2$, two against $Q_5$ and zero against itself.
For the reciprocal tails write $`h=a_{d-1}/Q_d`$. Its square scores
$d-2$ since $`a_{d-1}^2-a_da_{d-2}=(1-c)^{-2}`$ and $`h^2<a_{d-1}`$.
The low $1/h$ scores one against both $Q_d$ and $h$ and zero against
itself. In $G$ the entries in printed order score $1,2,2,4$ against
$Q_3$, using $`a_3^2>a_2^3`$ and $`a_4<a_3 Q_2<a_5`$. The internal
scores in lexicographic order of pairs are $1,1,2,1,3,3$.
These comparisons follow by substitution with
$0\le c/(1-c)\le1/19$.

Write the cost of a fixed test at index $p$ in units $Q_d/d$ as
$p+e$. The offsets at zero are given in
[the large-row calculation](switch-small.md), §2.
For $A_s$ the offset is
```math
e=s(R-3)+[s\le4](4/R-1),\qquad R=2\sqrt{(5-c)/(2-c)} .
```
It increases. $A_4$ is dearer than $A_5$ since $`4/R+2-R>0`$.
$A_3$ stays below $0.815$ and $A_6$ above $0.973$.
The offsets of $`A_4,A_6`$ can exceed one.

All other offsets decrease. For $s$ highs and $m$ lows of reciprocal
type use $sd(d-1-c)/(d-c)+md(1-c)/(d-1-c)$ before subtracting
the label sum. For $E_{s,t}$ use
$5s\sqrt{(2-c)/(5-c)}+5t(2-c)/(5-c)$. For $G$ the sum before
subtraction is $3q/(2q^2-1)+6/q+3q$ with $q=Q_2$.
Its derivative in $q$ is negative for $2\le q^2\le39/19$.
Substituting both endpoints gives the following enclosures.

| Label | Type and offset range |
|---:|---|
| 3 | $`B:[.39,.50]`$, $`G:[.87,.90]`$ |
| 4 | $`B:[.23,1/3]`$, $`D:[.51,2/3]`$ |
| 5 | $`B:[.15,.25]`$, $`D:[.33,.50]`$, $`E_{3,t}:[.38,.49]`$, $`E_{4,t}:[.52,.65]`$ |
| 6 | $`D:[.24,.40]`$ |

These give all required strict comparisons since $D$ and $E_{3,t}$
in row 5 occur at different residues. In particular every offset is
positive. Label 4 only needs $p=2k+1$ and $j=1,2$ as
$H_4(2k+1)=C(k)$, earlier indices miss by more than two and later
ones cost more than $k+1$.

## 2. Testing the next integer index

For $d=2,3,5,6,7$ apply [the two-index lemma](one-table.md), §2.
An integer row can win only at $`p_d-1,p_d`$. Every integer winner
has displacement $`D=cW/(d-c)<1`$ and is a longest qualifying
partition at its index. Thus a qualifying integer test at $p_d-1$
excludes a winner at $p_d$. Any fixed test at or above $p_d$
loses to the baseline there by positivity of the offsets.
Below $p_d-1$ even bonus three cannot qualify by the same step
bound as for the integer rows.

The only issue left is a fixed test at $p=p_d-1$ followed by an
integer winner at $p+1$. Necessarily $M=H_d(p)+z$ with $1\le z\le3$.
We have $`p<2700`$ since $`H_d(2700)>C(1000)`$ in all five rows.
Label 7 has no fixed tests. The only negative main multiplicity
in a relevant fixed cell is $D_7$ in label 6 at $M=67,p=31$.
Indeed $p\ge17,20,27,31$ respectively for $d=2,3,5,6$ by the
baseline formula, and the four largest tail label sums are
$18,9,30,37$. Compare each sum with $p$ in its residue.
At 67 the later test has $(p+1,n)=(32,12)$ and its price increases
from $`32/\sqrt6>13`$.

For the later price let $n$ be the longest length, $w=dn-(p+1)$.
The code verifies $`(d-1)(p+1)>2w`$ in every test considered, so
```math
Y(c)=\frac{p+1-cn}{\sqrt{(d-c)(1-c)}}
```
increases by the derivative test in the two-index lemma.
Use $Y\le k+1$ to restrict $c$ to $`[0,b]`$, rounding $b$ upwards.
A later winner then requires
```math
1-bw/(d-b)\le\max_{0\le c\le b}e(c).
```
At label 2 the code tests the exact offset at $b$ by squaring.
For the other labels the upper bounds in §1 suffice. Including
unavailable cells at labels 5 and 6 only enlarges the test.

Run the blocks in order beside [inverse.py](../inverse.py), with
assertions enabled. The first uses its [fixed-index integer formula](../cert/inverse-menu.md)
to find the longest length or report infeasibility.

~~~python
from fractions import Fraction as F
from math import isqrt
from inverse import inverse_word
from stability.query_catalogue import baseline as H

def W(d,p,M):
    word,l=inverse_word(d,p,M)
    return (d-1)*l+sum(d-int(i) for i in word)

def later_cases():
    for d in (2,3,5,6):
        for p in range(1,2700):
            for z in (1,2,3):
                M=H(d,p)+z
                k=(1+isqrt(8*M-7))//2
                if not 12<=k<1000 or inverse_word(d,p,M) is not None:
                    continue
                w=W(d,p+1,M)
                n=(p+1+w)//d
                assert (d-1)*(p+1)>2*w
                def fits(c):
                    return (p+1-c*n)**2<=(k+1)**2*(1-c)*(d-c)
                if not fits(F(0)):
                    continue
                a,b=F(0),min(F(1,20),F(191,100*k))
                if not fits(b):
                    for _ in range(18):
                        mid=(a+b)/2
                        if fits(mid): a=mid
                        else: b=mid
                r=1-b*w/(d-b)
                if d==2:
                    s=((3,6,6),(5,4,0))[p%2][z-1]
                    if not s: continue
                    h=4*(5-b)/(2-b)
                    l=int(s<=4)
                    if (s*h+4*l)**2 < (r+3*s+l)**2*h:
                        continue
                elif d==3:
                    if z!=1 and not (z==2 and p%3==0):
                        continue
                    if (F(1,2) if z==1 else F(9,10))<r:
                        continue
                elif (F(13,20) if d==5 else F(2,5))<r:
                    continue
                yield M,d,p+1,n,b
~~~

## 3. Strict comparisons on the 22 remaining intervals

For each of the 19 exclusions, compare $Y(l)$ to upper bounds on a
competing price on $`[l,r]\subseteq[0,b]`$. The bounds in the code
are on **squares** of normalized prices.

* Use the integer test at the baseline index of label 3, switching
  to label 2 at 137 and label 5 at 5258 and 5259. The function
  $I$ bounds the numerator at $l$ and the denominator at $r$.
* At 93 use six $Q_3$, three $h$ and one $1/h$ in row 3.
  At 212 use eight $Q_4$, three $h$ and two $1/h$ in row 4,
  or the stable choice $21+U$. These reciprocal tests score
  exactly 93 and 212. The bound $B$ uses that $`a_{d-1}/a_d`$
  and $1/a_{d-1}$ decrease. For the stable choice use that
  $`a_3/a_2`$ increases.

At the three exceptional targets the earlier $A_6$ itself cannot win.
Up to $b=1/200$ for 213, compare to the three-group list. Up to
$b=1/300$ for 1894 and 1895, compare to $`24Q_6+10/Q_6`$, scoring
$1896$. Beyond these cutoffs the next integer price is strictly
cheaper than $A_6$, since $`e_{A_6}+D`$ increases and exceeds one
at the cutoff.

For the three-group list, the exact scores stay unchanged up to
$1/20$ by the [three squared entries](../tailopt/small-shift-continuation.md)
there. Its squared normalized price is
```math
\frac{(7a_3a_5+4a_3a_7+a_5a_7)^2}{a_3a_5a_7}.
```
The function $S(l,r)$ bounds this from above and $S(r,l)$ from below.
The last comparison to the row-4 test scoring 212 excludes this list
at both 211 and 212. The function `compare` compares sums of two
square roots exactly.

~~~python
from inverse import main_index, compare

def a(d,c):
    return (d-c)/(1-c)

def I(d,p,n,l,r):
    return (p-n*l)**2/((d-r)*(1-r))

def B(d,m,j,l,r):
    return a(d,r)*(m+3*a(d-1,l)/a(d,l)+j/a(d-1,l))**2

def S(l,r):
    u,v,w = (a(i,r) for i in (3,5,7))
    return (7*u*v+4*u*w+v*w)**2/(a(3,l)*a(5,l)*a(7,l))

def parts(b,N):
    for i in range(N):
        yield i*b/N,(i+1)*b/N

cases=list(later_cases())
assert len(cases)==22
for M,d,p,n,b in cases:
    if M in (213,1894,1895):
        assert (d,p,n)==((2,31,19) if M==213 else (2,89,51))
        continue
    for l,r in parts(b,256):
        y=I(d,p,n,l,l)
        if M==212:
            u=a(2,r)*(2+a(3,r)/a(2,r))**2
            assert y>B(4,8,2,l,r) or compare((y,0),(289,u))>0
        elif M==93:
            assert y>B(3,6,1,l,r)
        else:
            h=2 if M==137 else 5 if M in (5258,5259) else 3
            q=main_index(M,h)
            t=(q+W(h,q,M))//h
            assert y>I(h,q,t,l,r)

for p,n,b in ((31,19,F(1,200)),(89,51,F(1,300))):
    m=(p-19)//2
    def A(c):
        return m*m*a(2,c),36*a(5,c)
    assert compare(A(b),(I(2,p,n,b,b),0))>0
    for l,r in parts(b,64):
        upper=S(l,r) if p==31 else I(6,154,34,l,r)
        assert compare(A(l),(upper,0))>0

for l,r in parts(F(1,20),256):
    assert B(4,8,2,l,r)<S(r,l)
~~~

Finally these checks certify all three strict examples in the
proposition, using the full candidate comparison at rational shifts.

~~~python
from inverse import solve, score, word_vector

for M,c in ((213,F(1,50)),(1894,F(3,500)),(1895,F(3,500))):
    k,_,rows,win=solve(M,c)
    A0={i:a(i,c) for i in range(1,8)}
    assert win==[2] and rows[2]==word_vector(A0,M,2,main_index(M,2))
    assert score(c,rows[2])==(216 if M==213 else 1900)
~~~
