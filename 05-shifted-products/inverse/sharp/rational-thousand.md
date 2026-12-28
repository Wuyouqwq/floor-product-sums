# Rational row ties from one thousand

**Theorem.** Let $`C(k)<M\le C(k+1)`$, $k\ge1000$, and let $c$ be
rational with $`0<ck\le1.91`$. No three distinct labels selected by the
[first-index rules](switch-thousand.md) have equal prices. In particular
the minimum in that table is attained at at most two labels.

The [theorem from ten thousand](rational-small.md) leaves only
$`1000\le k<10000`$. On this interval an integer row bounds the
denominator of $c$ tightly enough to exclude the three required
square classes coinciding by a short integer check. We need no
approximation to the prices.

## 1. Remaining types

Write $c=A/B$ in lowest terms, $D_i=iB-A$. By
[the common-class argument](rational-bounds.md), §1, the principal
radicals and all secondary terms have the same square class.
Indeed each secondary term has size below 100, while each feasible
price in original units exceeds $k\sqrt{1-c}$. Write $`D_i=g x_i^2`$
for each individual radical in this class, with $g$ squarefree.
We have $B\ge524$, $g\mid i-j$ for every two principal labels and
$g\le3$.

Apply the denominator elimination of [the earlier theorem](rational-small.md),
§1, splitting its first line into two cases.

* For the reciprocal type at 3 there is no extra factor from index 1,
  so $x_3\le4\cdot6=24$.
* For $G$ the numerator $`N=\sqrt{D_1D_2}`$ is integral and
  $\gcd(x_3,N)\le2$ since $`\gcd(D_3,D_1D_2)\mid2`$.
  Thus $x_3\le2\cdot2\cdot6=24$ as well.

A triple containing label 3 has $g\le2$ because only two labels are
multiples of 3. Hence $`x_3^2=(3-c)B/g>24^2`$. For the next three
eliminations at indices $4,6,5$, the bounds $15,28,21$ in that order
are all strictly below $\sqrt{(i-0.002)524/3}$. The case of three
denominators listing index 5 is impossible as before, since the
difference of the first two scaled prices gives $x_5\mid B$.

The remaining labels are drawn from $`\{1,2,3,5,6,7\}`$, so $g\le2$
as no residue class modulo 3 contains three of them. The types left
are $P,V$ at 1, integer rows $I$ at the five larger labels, and
$`A_5,A_6`$ at 2 or $`E_3,E_4`$ at 5 without a low entry.

## 2. An integer row

Let $i$ be any integer row in the triple. At its chosen index $p$
and length $n$ write $W_i=in-p$. We have $`W_i>0`$ since otherwise
all labels equal $i$ and splitting one into $i$ units preserves the
score and increases the length. By [the integer constraint](rational-bounds.md),
§2, $`x_i\mid W_i`$. In fact after scaling by $\sqrt{B/g}$ each
price is an integer minus $Bw_i/g$ with $`w_i=W_i/x_i`$ on integer
rows and zero elsewhere. All differences of the $w_i$ are integers
since $\gcd(B,g x_i)=1$. Their common reduced denominator has square
dividing all label differences if all rows are integer, so it is one.

From [the length bound](switch-thousand.md), equation (2),
```math
\frac{W_i}{(i-1)\sqrt{k}}
\le \frac{i}{\sqrt{k}}+
\sqrt{2\sqrt i(1+1/k)+(8i+2)/k}\lt 2.55
```
by substitution of $i=7$, $k=1000$. Consequently
```math
1\le x_i\lt 1530,\qquad
A=\frac{ck\,g x_i^2}{(i-c)k}
\lt g\frac{1.91\cdot2.55^2\cdot36}{7-0.002}\lt 64g ,
```
using monotonicity of $(i-1)^2/(i-0.002)$. The first loop below
reconstructs $B$ from $i,g,x_i,A$ and even relaxes the shift bound
to $B\ge500A$. No triple of labels has the required square class.

## 3. No integer row

Now the labels are $1,2,5$ and $g=1$. The exact calculation of
[the earlier theorem](rational-small.md), §4, through the divisibility
$x_1\mid f(2)f(-2)$ applies unchanged. It uses only the fixed scores
and bonus order, preserved by [the first-index rules](switch-thousand.md).
The main counts exceed the tail multiplicities since $p\ge\sqrt{2iM}-1$
at these fixed tests. With $x=x_1$, $y=x_2$ we now have
```math
x\ge23,\qquad 0\lt y^2-2x^2=A\le x^2/499,\qquad
4y^2-3x^2=x_5^2
```
from $B\ge524$ and $B\ge500A$. The second loop excludes the last
square in all 883 tests.

~~~python
from math import gcd, isqrt
labels = (1,2,3,5,6,7)

def square_class(d, A, B, g):
    D = d*B-A
    return D == g*isqrt(D//g)**2

for g in (1,2):
    for i in labels[1:]:
        for x in range(1,1530):
            for A in range(1,64*g):
                B, r = divmod(g*x*x+A, i)
                if r or B < 500*A or gcd(A,B) > 1:
                    continue
                assert sum(square_class(d,A,B,g) for d in labels) < 3

tests = 0
for t in (6,2):
    for e in (0,1):
        def f(s):
            return 3*(t*s+3)**2-(46*s-73)*s*(t*s+3)-8*e
        N = abs(f(2)*f(-2))
        assert N > 0
        for x in range(23,N+1):
            if N%x:
                continue
            for y in range(isqrt(2*x*x)+1, isqrt(2*x*x+x*x//499)+1):
                tests += 1
                v = 4*y*y-3*x*x
                assert isqrt(v)**2 != v
assert tests == 883
~~~
