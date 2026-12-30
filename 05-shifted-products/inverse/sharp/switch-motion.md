# How do the switches move when the target goes up by one?

At a target $M$ write $c_{de}(M)$ for the switch of the
minimum-sum function $S_c(M)$ from label $d$ to $e$.
Call a decrease of this shift a left move and an increase a right move.
On a [common plateau](../common.md) every switch stays fixed.
When a switch moves, it can move either way.

For example take $M=2\,940\,013\,377\,868\,499\,602$ and watch
the switch $7\to6$. Here are its first moves, from target $M+h$
to $M+h+1$.

| $h$ | Direction | Label whose price rises |
|---:|:---|---:|
| 23,438–23,440 | Right three times | 6 |
| 33,650–33,652 | Left three times | 7 |
| 74,045–74,047 | Left three times | 7 |
| 88,871–88,873 | Right three times | 6 |

Two consecutive left groups in this example are separated by
40,392 steps without a move. Below we group moves only when
they belong to the same baseline.

**Theorem.** For a typical large target, on the scale $(2M)^{1/4}$
the two groups of moves come from merging two arithmetic
progressions with independent uniform initial phases. If $e\gt1$
the limiting sequence of group directions is almost surely
**Sturmian**. Among all consecutive strings of $n$ letters
there are just $n+1$ different strings, and any two have left
counts differing by at most one. At the last switch ($e=1$)
only left moves occur on this scale.

Usually a change in the whole function moves one or two switches.
Yet **all five** can move on one step, with directions
left, right, left, right, left. This happens infinitely often.

## 1. The exact step sizes

Use $C(R)=\binom R2$ and
[the large-remainder table](longest-ties.md#4-the-counts-far-below-the-ordinary-endpoint).
At index $p=dR+u$, write $B=dC(R)+Ru$.
As the target passes from $B+z$ to $B+z+1$ the length
of the winning digit partition decreases by $m_d(z)$.
Here is the complete rule far from the small remainders.
An empty entry means zero.

| Label | $m_d(0)$ | $m_d(1)$ | $m_d(2)$ | Sum |
|---:|---:|---:|---:|---:|
| 2 | 1 | | | 1 |
| 3 | 2 | | | 2 |
| 5 | 3 | 1 | | 4 |
| 6 | 3 | 1 | 1 | 5 |
| 7 | 4 | 1 | 1 | 6 |

Indeed the successive positive slacks of the digit partitions
are respectively empty, empty, $(3)$, $(3,4)$ and $(4,5)$.
The next baseline has one more main entry and $d$ fewer small
ones. Thus the total length lost is $d-1$.
If $B$ is the baseline for the current $(R,u)$, the future
baselines at this same index are exactly
```math
 B(q)=B+qu-\frac d2 q(q+1),\qquad q=0,1,2,\ldots             \tag{1}
```
as long as the remainder $u-dq$ is in range. This accounts
for the slight shortening of each successive spacing.

At a fixed positive shift a decrease of length by $m_i$
in label $i$ raises its price by $cm_i/\sqrt{i-c}$.
Suppose $d,e$ are adjacent on the same path before and after
a step and the indices are unchanged. On the regular cells
above, evaluate both new prices at the old crossing. For all
large targets the crossing moves left precisely when
```math
 m_d/\sqrt d\gt m_e/\sqrt e,                                  \tag{2}
```
and right for the reverse inequality. Use $m_1=0$.
Indeed $c=O(M^{-1/2})$ there, the slopes of the normalized
prices differ by a positive amount on the scaled axis, and
the two expressions at zero cannot tie unless both increments
vanish. The latter follows from the distinct square classes
and the bounded list of possible increments. If both vanish
the crossing is unchanged.

## 2. Reading the directions from two progressions

As in the [joint score law](score-law.md) take a uniform target
through $X$ and put $t=\sqrt{2M}$. Condition on a typical path.
In a window $0\le h\le C$ of fixed size consider targets
$M+\lfloor h\sqrt t\rfloor$. On compact interiors of the limiting
phases every first index stays fixed, all remainders are large,
and the full path persists. This is the same uniform estimate
as in the [width calculation](common-widths.md#3-how-the-winning-pieces-cut-out-an-interval).
For $i=d,e$ with $i\gt1$, (1) and the score law give the limiting
group locations on the $h$ axis:
```math
 \boxed{\quad \sigma_i(Z_i+q),\quad q=0,1,2,\ldots,\qquad
        \sigma_i=\sqrt{2i w_i}.\quad}
```
Conditional on the intercepts the $Z_i$ are independent uniforms
on $(0,1)$. Different groups therefore have different limiting
locations almost surely. This gives the joint limit for all
groups in any bounded window. For any fixed number of groups
one can then increase the window until the probability of
missing one is arbitrarily small.

With $x$ the limiting scaled switch $tc_{de}(M)$ and
$\alpha_i=(1-1/i)/2$, the corresponding limit of the displacement
```math
 t^2\left(c_{de}(M+\lfloor h\sqrt t\rfloor)-c_{de}(M)\right)
```
at finitely many specified times is
```math
 \frac{x}{\alpha_d-\alpha_e}
       \left(\frac{e-1}{\sqrt e}N_e(h)
                   -\frac{d-1}{\sqrt d}N_d(h)\right),\qquad
 N_i(h)=\lfloor h/\sigma_i+1-Z_i\rfloor
```
with $N_1=0$. Each group raises a normalized price by
$(i-1)c/\sqrt i+o(1/t)$. Divide by the derivative difference
$t(\alpha_d-\alpha_e)+o(t)$ as in the
[switch expansion](switch-fluctuations.md). The sampling times
avoid the limiting locations almost surely.

For $e\gt1$ put $a=\sigma_d/\sigma_e$ and $f=1/(1+a)$.
The ratio is irrational almost surely since the initial
intercepts have a joint density even after restricting to a path.
Index the merged groups starting at zero. The left groups
have positions
```math
 \lfloor q(1+a)+b\rfloor,\qquad b=1+aZ_d-Z_e .
```
Indeed the number of right groups preceding the $q$-th left
one is $\lfloor a(q+Z_d)-Z_e\rfloor+1$. Thus the indicator
of a left group at position $m$ equals
```math
 \lfloor f(m+1-b)\rfloor-\lfloor f(m-b)\rfloor
```
almost surely, by counting integers in the relevant interval.
Telescoping proves balance and the limiting left frequency $f$.
For a string of length $n$ the initial phase lies between
successive cuts of the circle at $0,\{-f\},\ldots,\{-nf\}$.
All $n+1$ intervals occur by irrational rotation, and two
different intervals give different prefix sums at some length.
This proves the stated complexity. It describes the limiting
sequence. At finite targets the spacings change as in (1).

## 3. How often a specified crossing moves

Count steps $M\le X$ where the same sequence of distinct labels
occurs before and after the step, with $d,e$ consecutive.
For $i=d,e$ let $K_i$ be the first coefficient in the
[common count](common-count.md#1-which-steps-of-the-staircase-matter)
using weight one at $i$ alone and restricting to these paths
in the limiting integrand. Use $K_1=0$.
Let $C_{de}$ denote the single-pair coefficient
$\sqrt2\rho_{de}\int\!\int (P^*_{de}-P^{\rm sep}_{de})$
of [Part XXIV A](../../forward/24-count.md#1-the-constants-and-the-inputs),
using $C_{d1}=0$.
Write $v_i$ for the number of nonzero entries in row $i$
of the increment table, and $v_1=0$.
Among the common offsets $0\le z\lt v_e$ let $n_L,n_R$
count respectively left and right outcomes in (2). Then
```math
 \begin{aligned}
 \#\text{left}&=v_d K_d X^{3/4}-n_R C_{de}\sqrt X\log X+O(\sqrt X),\\
 \#\text{right}&=v_e K_e X^{3/4}-n_L C_{de}\sqrt X\log X+O(\sqrt X).
 \end{aligned}
```
Indeed, away from $O(\sqrt X)$ endpoint or small exceptions,
a length change is exactly a mark with offset $0\le z\lt v_i$.
The [bounded translate argument](common-count.md#2-all-fixed-lower-bounds-on-the-length-give-the-same-two-terms)
keeps the entire path unchanged at each mark up to the same
error. Count all changes in $d$ as left moves and all in $e$
as right moves. When both change exactly one of these two
counts must be removed according to (2). Unequal offsets
cost $O(\sqrt X)$ and equal ones have the displayed coefficient.
This also shows that among the steps that change the function,
a proportion tending to one change just one winning label's
price. Its winning interval shrinks at one end if it is the first
piece, and at both ends otherwise.

## 4. Moving all five switches at once

Count steps on the path $7,6,5,3,2,1$ with the same digit
indices at both targets, large remainders, and the pure price
unchanged. Let $N(X)$ count those through $X$ moving all five
switches. Then
```math
 X^{1/4}(\log X)^4\ll N(X)\ll_\epsilon X^{15/32+\epsilon}.
```
A change at every edge requires a length change at one or both
of its ends. At least three different labels are required just
to cover the three disjoint edges $(7,6),(5,3),(2,1)$.
The [three-representation bound](../../forward/25-grouped.md)
applies to the three marks. Conversely the
[eight-factor construction](../../forward/25-products.md)
gives the full path with fixed interior margins and offset-zero
hits at exactly $7,5,2$. Its chosen indices persist at $M+1$
by the same margins. Formula (2) gives left, right, left,
right, left, proving the lower bound.

## 5. Checking the first example

Run from [inverse](../README.md). The three positions following
each baseline in labels 7 and 6 can be checked by exact comparison
of the old and new algebraic roots.

~~~python
from curves import pieces
from compact import C
M = 2940013377868499602
prices, _ = pieces(M)
for d,p,_,n in prices[:2]:
    R = (p-n)//(d-1)
    u = p-d*R
    B = d*C(R)+R*u
    for h in (B-M, B-M+u-d):
        for z in range(3):
            old = pieces(M+h+z)[1][0]
            new = pieces(M+h+z+1)[1][0]
            assert old.order(new) == (1 if d==7 else -1)
        print(d,h)
~~~

The output gives $7$ at 33,650 and 74,045, and $6$ at 23,438
and 88,871.
