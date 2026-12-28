# When does the 36th family first become necessary?

At $c=10^{-6}$ the first **76,952,194,971** positive integer targets
can all be covered by 35 families. The next target forces 36. Its
unique optimizer has **392,305 coordinates** of just **three** sizes,
in the original units
```math
(\sqrt{1-c})^{[392302]},\quad
(\sqrt{5-c})^{[2]},\quad (3-c)/\sqrt{5-c}.
```
Its score is exactly 76,952,194,972. This also answers a different
question. How long must a list be before one can exhibit enough
optimizers to force all 36 families? We give both sharp thresholds
for the whole [36-family interval](../closure.md).

## 1. Precise statement

Fix $0\lt c\lt c_{30}=0.0000034639896\ldots$. A family has two free
multiplicities and a fixed finite multiset. A cover supplies at least one
minimizer per target in the unrestricted problem. Put $C(k)=k(k-1)/2$.
Let $`M_*`$ be the first $L$ such that the prefix $1,\ldots,L$ needs 36
families. Let $`N_*`$ be the least $N$ such that the targets admitting
a minimizer with at most $N$ positive coordinates together need 36
families. Both questions use the unrestricted optimum. Imposing a
dimension bound before solving the minimization would change the problem.

**Theorem.** Define
```math
\lambda_*=\frac83\left(\frac{13}{\sqrt5}-\frac{17}3\right)
         =0.39229353288743078\ldots,\qquad
m=\lceil\lambda_*/c\rceil.
```
There is an integer $`k_*`$ satisfying
```math
\boxed{m+6\le k_*\le m+41,\qquad M_*=C(k_*)+1,\qquad N_*=k_*-2.}
```
To find it exactly, try at most 36 consecutive integers $k$ starting
at $m+6$. At target $C(k)+1$ use the [all-target comparison](../all-targets.md).
Stop at the first $k$ where the following list wins **strictly** against
all other tests. In normalized coordinates $y=x/\sqrt{1-c}$ it is
```math
\mathcal T_k=(1^{[k-5]},Q_5,Q_5,a_3/Q_5),\qquad
a_i=(i-c)/(1-c),\qquad Q_i=\sqrt{a_i}.
```
In particular $`N_*=\lambda_*/c+O(1)`$ whereas
$`M_*=\lambda_*^2/(2c^2)+O(1/c)`$. The finite length needed to
witness the lower bound and the [unbounded length over all targets](coordinates.md)
are different quantities.

| $c$ | $`k_*`$ | First prefix endpoint $`M_*`$ | Shortest witnessing bound $`N_*`$ |
|:---|---:|---:|---:|
| $1/300000$ | 117695 | 6925997666 | 117693 |
| $10^{-6}$ | 392307 | 76952194972 | 392305 |
| $10^{-7}$ | 3922947 | 7694754620932 | 3922945 |
| $10^{-8}$ | 39229367 | 769471597995662 | 39229365 |

## 2. Why a single test decides both thresholds

The [standard cover](two-multiplicities.md) for this range uses the
family with free values $1,Q_5$ and fixed entry $`a_3/Q_5`$ only for
$\mathcal T_k$. Through target 66 the [initial lists](intermediate-families.md)
need no such choice. Above 66, label 1 uses it only for $M=C(k)+1$.
All other integer and fixed-tail representatives, pure ones and the
second stable jump use the other 35 families. In particular a tie
with any other label permits omission of this family at that target.
The first stable jump beats the alternative pair of $Q_2$'s throughout
the shift interval by the [stable comparisons](../stable-formula.md).

For the matching lower bound use the [34 tests](forced.md) with
the [extended range](thirtieth.md). Retain their 32 tests with
$10000\le k\le30000$, the five small exceptions and 213. Replace
the two large stable tests by target 1 and the first strict winner
$`\mathcal T_{k_*}`$. The former has just two normalized ones.
The proof in Section 3 below gives $`k_*>110000`$.

Here is why the count is unchanged. The retained tests already need
$19+9+6=34$ families. None involves a normalized one, and each of
their possible lists has at least two different values. Thus the
two ones require another family. Two lists in one family can differ
in multiplicity at at most two numerical values. The new strict winner
differs from the two ones at three values. Against a retained test,
its ones also change, so at most one other multiplicity could change.
The only overlaps to check are $Q_5$ and $`a_3/Q_5`$. For a row-5 test
the main count differs from two and a reciprocal or digit 1 occurs.
For the row-2 mixed tests the $Q_2$ count and the $Q_5$ count both
differ. All other retained supports are disjoint from the two nonunit
values by the support check in the 34-test proof. This forces 36.

Every retained test has a minimizer of length at most 30001 by
[the length bound](coordinates.md#3-the-actual-number-of-coordinates).
The new list has length $`k_*-2`$. Before its first strict win, 35
families suffice for the prefix. For the length question, any target
requiring $\mathcal T_k$ as its only minimizer has length $`k-2\ge k_*-2`$.
All remaining targets admit one of the other 35 families. This proves
both threshold assertions once the search interval is established.

## 3. The rival that delays the first win

Let $\tau(c)=(13-3c)/\sqrt{(1-c)(5-c)}-5$. The normalized price
of $\mathcal T_k$ is $k+\tau(c)$. For $k\ge12$ the label-4 test
at $C(k)+1$ has price
```math
k+kq+\ell-\frac{ac}{4\sqrt{(1-c)(4-c)}},\qquad
q=Q_4/2-1,\quad
\ell=\frac{\sqrt{(1-c)(4-c)}}{3-c},\quad
a=2+2[k\text{ even}].
```
This follows by substituting the main multiplicity $(2k-3a)/4$.
At zero shift the offset of label 4 is $2/3$. It starts below
$\tau(0)$, and its leading increase is $3kc/8$. Equating these
leading terms gives $`\lambda_*`$.

Here are uniform inequalities for $0\lt c\lt 0.000003464$.
```math
\frac{3c}8\le q\le\frac{3c}8+0.38c^2,\qquad
\frac38\lambda_*+2.58c
\lt \tau-\ell+\frac{ac}{4\sqrt{(1-c)(4-c)}}
\lt\frac38\lambda_*+2.86c .
```
Rationalize $q$ and use $2.14\lt\tau'\lt2.15$,
$0.19\lt-\ell'\lt0.20$. The derivatives are
$`(24-4c)/[(1-c)(5-c)]^{3/2}`$ and
$(c-7)/(2(3-c)^2\sqrt{(1-c)(4-c)})$, respectively.
If $`k\le\lambda_*/c+6`$, then $kc\lt0.393$ and
$`kq\le 3\lambda_*/8+(2.25+0.38\cdot0.393)c`$.
Label 4 is strictly cheaper. For $`k\ge\lambda_*/c+8`$, the inequality
reverses strictly. This proves the claimed lower bound, including the
case when $`\lambda_*/c`$ is an integer.

## 4. A win within 34 consecutive rows

Consider $m+8\le k\le m+41$. Then $`k>110000`$ and
$`\lambda_*\le kc\lt0.393`$. The two other label-1 prices exceed
$k+\tau$, and label 4 has just been excluded. It remains to beat
$d=2,3,5,6,7$ simultaneously.

For such a test put $s=\sqrt d$, $b_d=(s-1)/2$,
$\alpha_d=(d-1)/(2d)$ and $t_d=ks+(d-s)/2$.
The index $p$ and normalized price $Y$ satisfy
```math
p\gt t_d-0.00006,\qquad
Y\ge (p/s)(1+\alpha_d c)-3c\sqrt k .
```
Indeed the score is at most $H_d(p)+3\le(p-d/2)^2/(2d)+3$,
so $p\ge s\sqrt{k(k-1)-4}+d/2$. For the price inequality use the
[displacement bound](switch-small.md#1-integer-tests-and-explicit-displacement-bounds).
The fixed tails have positive offset and $`Q_d/s\ge1+\alpha_d c`$.
In an integer test the deduction is
$`cQ_d W/[d(d-c)]`$, with
$W\le(d-1)(d+\sqrt{2P+6d})$, $P=s(k+1)+d+1$.
Since $`Q_d(d-1)/[d(d-c)]\lt1/2`$, the stated bound follows.

Now $3c\sqrt k\lt0.004$ and $\tau\lt0.8138$.
Rows 6 and 7 already lose, since
$`b_d+\alpha_d\lambda_*-0.004-0.00006>0.8138`$.
For the other rows it suffices to have
```math
\{t_2\}\in[.01,.26),\quad
\{t_3\}\in[.01,.42),\quad
\{t_5\}\in[.01,.89).
```
Then $p\ge\lceil t_d\rceil$, and
$`b_d+\alpha_d\lambda_*+(1-\{t_d\})/s-0.004>0.8138`$
in all three rows. This makes $\mathcal T_k$ the unique minimizer.

To verify that the three intervals are reached within any 34
consecutive steps, translate their product back by
$j(\sqrt2,\sqrt3,\sqrt5)$, $0\le j\le33$, modulo one. The following
integer check shrinks the translated intervals using both rational
bounds on each square root. The shrunken boxes still cover the
whole unit cube. In each coordinate the active intervals are constant
on half-open pieces between consecutive endpoints, so testing left
endpoints is exhaustive. This proves the upper bound.

~~~python
from math import isqrt
S = 10**8
boxes = []
for j in range(34):
    box = []
    for d,h in ((2,26),(3,42),(5,89)):
        a = isqrt(d*S*S)
        box.append(((S//100-j*a)%S, (h*S//100-j*(a+1))%S))
    boxes.append(box)

def covers(B,i=0):
    if not B or i == 3:
        return bool(B)
    def inside(x,pair):
        l,r = pair
        return l <= x < r if l < r else x >= l or x < r
    ends = {0} | {x for box in B for x in box[i]}
    return all(covers([b for b in B if inside(x,b[i])],i+1) for x in ends)
assert covers(boxes)
print("covered:",len(boxes))
~~~

## 5. Exact examples

For $c=A/B$ in lowest terms the following code uses the original
[exact comparison functions](all_paths.py). Run it from the parent
directory. It needs no scan over the preceding targets.

~~~python
from math import isqrt
from sharp.all_paths import early, point
from sharp.count_below import C

def first36(A,B):
    # Assumes 0 < A/B < c_30.
    m = (isqrt(5*(312*B)**2)-680*B)//(45*A)+1
    for k in range(m+6,m+42):
        M = C(k)+1
        T = (1,k,"T",0)
        tests = early(M)
        assert T in tests
        if all(point(x,T,A,B)>0 for x in tests if x!=T):
            return k,M,k-2
    raise AssertionError("no strict winner in the interval")

assert first36(1,10**6) == (392307,76952194972,392305)
~~~
