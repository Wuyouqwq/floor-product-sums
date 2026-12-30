# Three positions suffice to see every path

Write $C(k)=\binom k2,\ M=C(k)+j,\ 1\le j\le k$, and let
$k\ge12$ so that $M\gt66$. A path records the winning labels
of $S_c(M)$ as $c$ increases from zero to one. Read $761$ as
$7\to6\to1$. Repeated label 1 counts just once even if its
formula changes. Write $X$ for the exceptional list at 213.

The [all-path theorem](all-paths.md) gives 64 decreasing paths
ending in 1, and $X21$. Where in the row do they occur?

| Fixed $j$ | Number of paths | Exact set over all rows |
|---:|---:|:---|
| 1 | 15 | A nonempty subset of $5,4,3,2$ in that order, followed by 1 |
| 2 | 61 | All decreasing paths except $1,71,761$ |
| 3 | 32 | A nonempty subset of $7,6,5,3,2$ followed by 1, plus $X21$ |
| 4 | 31 | As for 3, without $X21$ |
| Every fixed $j\ge5$ | 32 | Every decreasing path omitting 4 |

**Thus positions 2, 3 and 5 already realize every path.**
All three are needed if the allowed positions must come from
the first five. Without this restriction the minimal sets are
exactly $\{2,3,j\}$ with $j\ge5$. In fact $X21$ forces 3,
$7654321$ forces 2 and the pure path forces $j\ge5$.
At position 5 the pure path occurs **only once**, at $M=158$.

Apart from $X21$ and the pure path, every entry in the table has
positive density among the allowed $k$ for its fixed $j$.
The [probability formula](path-law.md) gives each frequency.

## 1. Which paths have positive frequency?

Use [the limiting lines](../seven-rows.md#3-the-32-paths-through-the-missing-row)
on $\lambda=kc$. Subtract $k$ from the normalized minimum.
For $i=2,3,5,6,7$ the intercepts are independent uniform variables
on $[a_i,b_i]$, with
```math
 a_i=(\sqrt i-1)/2,\quad b_i=a_i+1/\sqrt i,\qquad
 \alpha_i=(1-1/i)/2
```
the last quantity denoting the slope. This holds for any fixed
$j$. At $j=1,2$ the two additional lines have fixed intercepts
```math
 \begin{array}{c|cc}
 j& A_1=\mu & A_4=\nu\\ \hline
 1&13/\sqrt5-5&2/3\\
 2&4\sqrt5-8&5/6
 \end{array}
```
At fixed $j\ge3$ only label 1 is added, with $\mu=1$.

For a proposed path let $d$ be its first and $e$ its last
nonpure label. With a fixed line 4, a positive frequency
requires and suffices that
```math
 \boxed{\displaystyle
 a_d\lt\mu-\frac{\mu-\nu}{\min(1,\alpha_4/\alpha_e)} .}         \tag{1}
```
For $d=4$ set $a_4=1/2$.
To see this, let $x_i$ be the time spent on each nonpure
line in the path multiplied by its slope. All $x_i$ must be
positive. The first intercept is $\mu-\sum x_i$.
At slope $\alpha_4$ the intercept required to touch the lower
envelope is $\mu-\sum \min(1,\alpha_4/\alpha_i)x_i$.
Indeed integrate the slope of the envelope up to its contact
with a supporting line of slope $\alpha_4$, or use successive
intercept differences. Thus
```math
 \sum x_i\lt\mu-a_d,\qquad
 \sum \min(1,\alpha_4/\alpha_i)x_i\ge\mu-\nu .
```
Equality in the second test is required if 4 is selected.
The largest weight occurs at $e$. These constraints admit a
relative interior exactly under (1), by putting nearly all
the required mass at $e$. When $d=4$ the equality sets the
first intercept to $\nu$. All other lower supports fit since
active intercepts increase as labels decrease. Even the
smallest upper support $b_2$ is respected: the required
intercept at 2 is at most $(\mu+2\nu)/3\lt b_2$.
Inactive lines can be placed strictly higher than required.
The positive volume assertion follows by the invertible
change of variables in [the frequency proof](path-law.md).

For $j=1$ this allows exactly the paths starting at most at 5.
For $j=2$ the two failures with a nonpure label have $d=7$ and
$e\in\{6,7\}$. A pure path is impossible at both positions
since $\nu\lt\mu$.

At fixed $j\ge3$ use the upper constraint at 2 directly, replacing
$(\alpha_4,\nu)$ by $(\alpha_2,b_2)$ and requiring strict
inequality. Even the hardest choice $d=e=7$ passes because
$\alpha_2(1-a_7)/\alpha_7\gt1-b_2$. Every nonempty subset is
possible. The pure path has zero density since $b_2\lt1$.

## 2. The missing paths really are impossible

A zero frequency would allow exceptional rows. We rule them out
using the [all-target selection](../all-targets.md). Label 4
is absent for $j\ge3$. For the first two positions the comparison
$\nu\lt\mu$ already excludes a pure path at every size.

At $j=1$ neither label 6 nor label 7 can start. The ordinary
digit prices at $i=6,7$ are at least
```math
 \sqrt i/2+\sqrt{k^2-k+2-\kappa_i/(4i)}\gt k+2/3
```
for $k\ge12$, with $\kappa_6=60,\ \kappa_7=63$.
The only other possibility in those two rows is the label-6
two-point reciprocal correction. It costs at least
$\sqrt6/2+\sqrt{k^2-k-2}+2/(5\sqrt6)\gt k+2/3$.
Compare with label 4 at zero and use descent.

At $j=2$, suppose 7 starts. We will find a shift where
**none of $7,6,1$ can win**, excluding both $71$ and $761$.
First let $k\ge6500$ and choose
```math
 c=0.294/k.
```
In normalized units label 1 costs at least
$k+4\sqrt5-8\gt k+0.94427$. Label 4 costs at most
```math
 (k+1/2)\sqrt{\frac{1-c/4}{1-c}}+
 \frac1{3\sqrt{(1-c)(1-c/4)}}\lt k+0.94362 .
```
Indeed in the [reciprocal formula](../compact.md#2-one-index-below)
put $p=2k+1,\ g=2$ and use $\lfloor p/4\rfloor+1\ge p/4$.
For the last inequality use $\sqrt{1+x}\le1+x/2$.

For $i=6,7$ we may assume $T_i(0)\le k+5/6$, since a higher
starting price cannot pass below label 4 by
[one-way crossing](switch-thousand.md). This also eliminates
the label-6 reciprocal correction, which costs at least
$\sqrt6/2+\sqrt{k^2-k}+2/(5\sqrt6)$ at zero.
Digit prices satisfy
```math
 k+a_7\lt T_7(0)\le T_i(0)=p/\sqrt i\le k+5/6
```
by the digit index and the initial victory of 7.
In the [length formula](../compact.md#1-six-ordinary-prices),
```math
 (2p-i)^2-8iM\le 8i(5/6-a_i)k,\qquad
 U\le1.15\sqrt k+3.5 .
```
Thus the length $l$ has $0\le l-p/i\le(6/7)U+3\le1.07\sqrt k$.
The exact normalized price is
```math
 T_i(0)\sqrt{\frac{1-c/i}{1-c}}-
 \frac{c(l-p/i)}{\sqrt{(i-c)(1-c)}}.
```
The square root is at least $1+\alpha_i c$, so the price exceeds
$k+a_7+0.294(5/12)-0.44c\sqrt k\gt k+0.94376$.
Thus label 4 is strictly cheaper than all three.

For $12\le k\lt6500$ even an initial victory of 7 is impossible.
This short integer check tests only necessary inequalities at
zero. It compares the index of 7 to the always feasible digit
prices and the price of 4. Run from [inverse](../README.md).

~~~python
from compact import C, index
def possible(k):
    M = C(k)+2
    p = index(7,M)
    return (36*p*p <= 7*(6*k+5)**2 and
            all(d*p*p <= 7*index(d,M)**2 for d in (2,3,5,6)))
assert next(k for k in range(12,6800) if possible(k)) == 6798
~~~

In fact $k=6798$ gives $M=23\,103\,005$ and path $721$.
This is the first start at 7 for position 2.

## 3. Why the fifth position is necessary

For any $k$ the path is pure exactly when $S_0(M)=k+1$.
This follows from [the normalized comparison](../stability/infinitesimal-one.md).
With $j\le5$ and $k\ge58$, the ordinary label-2 digit price is
strictly below $k+1$, since
```math
 1+\lceil\sqrt{4M}\rceil
 \le 2+\sqrt{2k(k-1)+20}\lt\sqrt2(k+1).
```
For $12\le k\le57$ that same test at $j=5$ succeeds except at
$k=13,18,23,40$. At $13,23,40$ the [ordinary table](../../forward/six-rows.md)
gives upper bounds $24/\sqrt3,\ 41/\sqrt3,\ 100/\sqrt6$
respectively, all strictly below $k+1$. At $k=18$ the maximum
just below 19 is 157. For instance the second column of label
2 has not yet been reached, and label 5 at index 42 supplies
the 157th point. Thus the only pure start for $j\le5$ is 158.

~~~python
from compact import C, index, solve
assert [k for k in range(12,58) if index(2,C(k)+5)**2 >= 2*(k+1)**2] == [13,18,23,40]
assert (solve(158).first,solve(158).points) == (158,171)
~~~

Every position from 5 through 18 has this pure example in row 18.
For $j\ge19$ use $k=j$. Finally at fixed $j$ there are only
finitely many pure starts, by the same label-2 bound with
$20$ replaced by $4j$. The [exceptional path at 213](all-paths.md)
occurs at $k=21,j=3$ alone.
