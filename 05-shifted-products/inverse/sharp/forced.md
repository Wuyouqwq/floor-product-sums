# Thirty families forced by 34 targets

At every fixed $`0<c\le3\cdot10^{-6}`$ the minimum number of
[two-multiplicity families](two-multiplicities.md) for rows
$k\ge10000$ is **30**. The proof uses 32 targets in rows $10000\le k\le30000$
and two in the stable range. Adding $k\le8$ and the price of 213 forces **36**.
These are lower bounds for the full problem, independently of the
[short-list upper bound](one-table.md).

The upper bounds on these restricted domains follow from the
[seven-row theorem](../ten-thousand.md) and the
[thirty-family construction](two-multiplicities.md). The point here
is to prove necessity with a small set of explicit targets. The
[rotation argument](effective-lower.md) separately explains how
one can force the same families arbitrarily far out as the shift
decreases.

## 1. Testing one family at a time

For each target we find all its minimizing lists, up to order and
zeros. If a single family can cover several targets then one can
pick a minimizer for each such that their multiplicities change
at at most two distinct coordinate values. This test also works
for three targets at once.

Write $a_i=(i-c)/(1-c)$, $`Q_d=\sqrt{a_d}`$, $`h_d=a_{d-1}/Q_d`$,
$`l_d=1/h_d`$, $`x=\sqrt{a_3/a_2}`$ and $`\rho=a_2/Q_5`$.
Use the functions $H_d$ of [the seven rows](../seven-rows.md).
Here are nine tests. A tail is padded with copies of $Q_d$ to
index $p$. The target is $H_d(p)+g$ and the normalized price at
zero is $S_0=(p+e)/\sqrt d$. For row 4 use the indicated odd $k$,
$p=2k+1$ and the same formula for $S_0$.

| $d$ | Index or row | $g$ | $e$ | Tail |
|---:|---:|---:|---:|---|
| 2 | 14144 | 1 | $17\sqrt{10}/5-10$ | $`Q_5^{[3]},\rho`$ |
| 2 | 15114 | 3 | $6\sqrt{10}-18$ | $`Q_5^{[6]}`$ |
| 3 | 17387 | 1 | $1/2$ | $`h_3^{[2]},l_3`$ |
| 3 | 25377 | 2 | $7\sqrt2-9$ | $`1/x,x^{[2]},\sqrt{a_2a_3}`$ |
| 4 | $k=10019$ | 1 | $1/3$ | $`h_4^{[2]},l_4`$ |
| 4 | $k=10407$ | 2 | $2/3$ | $`h_4^{[3]},l_4^{[2]}`$ |
| 5 | 22624 | 1 | $1/4$ | $`h_5^{[2]},l_5`$ |
| 5 | 28773 | 2 | $1/2$ | $`h_5^{[4]},l_5^{[2]}`$ |
| 6 | 50378 | 2 | $2/5$ | $`h_6^{[6]},l_6^{[2]}`$ |

The first qualifying index rule selects exactly the indicated tail
in its row. For instance $50378\equiv2\bmod6$, so the first
integer bonus is only one and this is the first tail giving two.
In row 4 the target is $C(k)+g$. At this price the stable choices
cannot qualify since they require offsets above $0.8,0.9$ respectively.
The code below checks the strict comparisons with all other rows.

Next take the 23 triples $(p,N,g)$ in `tests` below, with
$m=(p-N)/d$. Each prescribes a target
```math
B=dC(m)+mN+g.
```
In each case $`H_d(p-1)+3<B`$, and the longest partitions at $p$
reach $B$. Thus the [full word rule](longest-ties.md) supplies
all minimizers in the designated row. The code checks the test
for sharing families directly on these partitions.

## 2. Comparisons valid on the entire interval

Set $\alpha_d=(d-1)/(2d)$, $c_0=3\cdot10^{-6}$. Each test has
a feasible normalized price bounded above by
```math
S_0(1+\alpha_d c)+100c.                    \tag{1}
```
For the integer tests take $S_0=p/\sqrt d$. Indeed
$`1+\alpha_d c\le Q_d/\sqrt d\le 1+\alpha_d c+c^2`$ by squaring.
An integer price is at most $pQ_d/d$. In the other tests the tail
at zero has sum below 30, with each entry changing by a factor
at most $(1-c)^{-2}$. This proves (1) since $`S_0<30001`$.

Suppose a minimizer is from a different row $`j\in\{2,3,5,6,7\}`$
at index $v$. Its score is at most $H_j(v)+3$. Its price is at least
```math
\frac v{\sqrt j}(1+\alpha_j c)-3c\sqrt k.           \tag{2}
```
For a fixed tail the scaled offset is positive. For an integer
partition apply [the two-index bound](one-table.md), §2, using
its notation $U,W$. We have $`v<\sqrt j(k+1)+1`$ and
```math
U(U-j)\le v(v-j)-2jB+6j\lt 27k,\qquad W\le(j-1)U .
```
Thus $`U<6\sqrt k`$, giving (2) from
$`Q_j(j-1)/(j(j-c))<1/2`$.

For each $j$ the calculation chooses an integer $a$ for which
$`H_j(a)+3<B`$. Thus $v\ge a+1$. It then verifies
```math
\frac{a+1}{\sqrt j}\gt
\overline S_0\big(1+c_0(\alpha_d-\alpha_j)_+\big)
               +c_0(100+3\sqrt k),                          \tag{3}
```
using a rational upper bound $`\overline S_0\ge S_0`$. This gives
strict separation of (1) and (2) at **every** shift under consideration.
Sampling and the checks of $B$ put the target in the claimed row.
Except for the two row-4 tests the target exceeds $C(k)+2$ and (1)
is below $k+1$, excluding rows 1 and 4.

## 3. The integer calculation

Run this block with Python in this directory, with assertions on.
The output is the five rows and the group counts $1,1,2,12,7$.

~~~python
from fractions import Fraction as F
from itertools import combinations
from math import isqrt
from longest import longest

rows = (2,3,5,6,7)
c = F(3,10**6)
P = 10**16
def root(i):
    return F(isqrt(i*P*P),P)
def H(d,p):
    r=p%d
    return (p*(p-d)+r*(d-r))//(2*d)
def alpha(d):
    return F(d-1,2*d)
def check(d,k,B,S):
    # S is an upper bound at zero. It need not be a rational price.
    u=S*(1+c*alpha(d))+100*c-k
    assert 10000<=k<=30000 and 0<u<1 and 2*B<=k*(k+1)
    if d==4:
        assert u<F(7+(B-k*(k-1)//2),10)
    else:
        assert 2*B>k*(k-1)+4
    for j in rows:
        if j==d: continue
        a=int(S*root(j))
        assert H(j,a)+3<B
        L=S*(1+c*max(0,alpha(d)-alpha(j)))+c*(100+3*(isqrt(k)+1))
        assert (a+1)**2>j*L**2
    return True

t=root(10)+F(1,P)
for d,p,e,g in [(2,14144,17*t/5-10,1),(2,15114,6*t-18,3),
                (3,17387,F(1,2),1),(3,25377,7*(root(2)+F(1,P))-9,2),
                (5,22624,F(1,4),1),(5,28773,F(1,2),2),
                (6,50378,F(2,5),2)]:
    S=(p+e)/root(d)
    assert H(d,p-1)+3<H(d,p)+g
    check(d,int(S),H(d,p)+g,S)
for k,g in [(10019,1),(10407,2)]:
    check(4,k,k*(k-1)//2+g,k+F(1,2)+F(g,6))

tests = {
 2: [(14236,12,0)],
 3: [(17517,12,0)],
 5: [(22387,12,0),(22877,22,1)],
 6: [(24600,12,0),(25222,22,1),(24955,31,2),
     (25641,3,1),(26410,4,1),(27174,6,2),(27799,7,1),(28639,7,2),
     (26126,8,2),(29810,8,3),(26895,9,3),(28066,10,3)],
 7: [(68633,12,0),(48372,23,1),(50544,32,2),
     (32672,3,1),(52875,4,1),(27153,7,1),(46041,9,3)]
}
def score(x):
    return sum(m*(n-(i==j))*(i*j//len(x)) for i,m in enumerate(x,1)
               for j,n in enumerate(x,1))//2
for d in tests:
    groups=[]
    for p,N,g in tests[d]:
        m,r=divmod(p-N,d)
        assert r==0
        B=d*m*(m-1)//2+m*N+g
        S=p/root(d)
        check(d,int(S),B,S)
        assert H(d,p-1)+3<B
        V=longest(d,p,B)
        assert V and all(score(x)==B for x in V)
        groups.append(V)
    def share(*idx):
        from itertools import product
        return any(sum(len(set(col))>1 for col in zip(*v))<=2
                   for v in product(*(groups[i] for i in idx)))
    for i,j in combinations(range(len(groups)),2):
        if share(i,j):
            assert d==6 and i>=3
    for t3 in combinations(range(len(groups)),3):
        assert not share(*t3)
    print(d,len(groups))
~~~

## 4. Counting

In the integer tests no two groups can share a family, except
possibly among the last nine for $d=6$, where no three can share.
Thus we need at least
```math
1+1+2+(3+\lceil9/2\rceil)+7=19
```
families. The two offsets in each of rows 2, 3, 4 and 5 change
at least two tail multiplicities and the main multiplicity.
A fixed tail and an integer test in the same row also differ at
at least three places. For clarity, the main counts are different
by direct substitution. In rows 3 and 5 every integer test has
positive digit-one count and lacks the fixed reciprocal $l_d$
or the three special values in the second row-3 tail. In row 6
neither $l_6$ nor digit 5 occurs in the tested partitions.
Row 2 has no overlap in the tails.

Two more tests take $k=\lceil4/c\rceil$ with targets $C(k)+1$
and $C(k+2)$. At the first price we need $k-5$ ones with
$`Q_5,Q_5,a_3/Q_5`$, and at the second we need $k+2$ ones, by
[stable uniqueness](../tailopt/exact-targets.md) and sampling.
They differ in three multiplicities.

Across rows the only overlaps that need attention come from
$Q_5$ and digits of row 5 in the stable tail and the two row-2
tails. In comparing with row 5 its main count is in the thousands,
whereas the other tests use at most six copies of $Q_5$. The main
count of the other row also changes. At least one of the reciprocal
$l_5$ and digit 1 in row 5 is present and changes as well. Comparing
the row-1 and row-2 tails directly already changes the counts of
$`1,Q_2,Q_5`$. Pure ones are separate since all other tests outside
row 1 have at least two other values.

Here is an algebraic check that these comparisons of supports are
valid on the whole interval. Write each squared coordinate as a
ratio of integer polynomials in $c$ using $a_i=(i-c)/(1-c)$.
An integer digit has square $`a_i^2/a_d`$, including $a_d$ when
$i=d$. Its reciprocal tail has square $`a_d/a_{d-1}^2`$.
The three row-3 special values have squares $`a_2/a_3,a_3/a_2,a_2a_3`$.
By their linear factors these functions coincide only at the
indicated overlaps as identities. This argument also applies to the
[five small tests and 213](two-multiplicities.md), §§5–6. For all
these functions the sums of absolute coefficients of the numerator
and of the denominator are each at most 64 after
cancelling common factors of $1-c$. A nonzero difference after cross multiplication has
coefficient sum at most 8192. Removing any initial power of $c$
leaves an integer constant of magnitude at least one. The remaining
terms have total magnitude at most $`8192c_0<1`$.

Consequently the nine fixed tails and two stable lists add eleven
families to the nineteen, proving the lower bound of 30. The five
small tests and the [unique list at 213](../tailopt/small-shift-continuation.md)
add six more by the same support argument as in the earlier cover.
The 36-family upper bound here concerns these indicated domains.
The [all-target theorem](../all-targets.md) and [common table](one-table.md)
cover the intervening rows as well.
