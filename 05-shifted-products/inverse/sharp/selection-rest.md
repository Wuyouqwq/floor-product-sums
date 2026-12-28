# The reciprocal tests at the remaining shifts

Write $C(k)=k(k-1)/2$, $`C(k)<M\le C(k+1)`$, $k\ge12$ and
$`0<c<1`$. Use normalized prices, $a_i=(i-c)/(1-c)$ and
$`Q_i=\sqrt{a_i}`$. Let $R_d(h,\ell)$ consist of $h$ copies of
$Q_d$ and $\ell$ copies of $1/Q_d$, for $d=2,3$.

**Proposition.** Use the [seven-row tests](../seven-rows.md), §1,
with the [middle-range selection](selection-middle.md) and **one
additional correction at 93**. The full list of replacements at
label 2 is as follows. In each case replace the earlier $A_6$ by
the integer test at the next index, independently of $c$.

| $k$ | $M$ | Next index | Test | Score |
|---:|---:|---:|---|---:|
| 14 | 93 | 21 | $R_2(8,5)$ | 96 |
| 21 | 213 | 31 | $R_2(12,7)$ | 216 |
| 62 | 1894, 1895 | 89 | $R_2(38,13)$ | 1900 |

* If $c\ge1/20$ or $ck\ge1.91$, every global minimizer of form
  $R_2(h,\ell)$ is the selected label-2 integer test.
* If $c\ge1/20$, every global minimizer of form $R_3(h,\ell)$ is
  the selected label-3 integer test. There is no correction at label 3.

In particular, where the corrected selection gives a fixed tail,
the corresponding reciprocal list cannot even tie for the minimum
in the indicated range. The new correction also preserves all
global ties at smaller shifts. At 93 the reciprocal list is optimal
exactly on the closed interval given in §4.

## 1. A necessary budget test

Put $p=dh+\ell$, $Q=Q_d$ and $L=hQ+\ell/Q$. The score and price are
```math
B=dC(h)+h\ell
  =\frac{p(p-d)+\ell(d-\ell)}{2d},\qquad
L=\frac pQ+\frac{(a_d-d)h}{Q}.
```
These formulas hold for every shift under consideration. If $r=p\bmod d$,
the maximum score at index $p$ is
$`H_d(p)=[p(p-d)+r(d-r)]/(2d)`$, attained at $\ell=r$.
For $d=2,3$ the integer word in the seven-row tests is empty.
The integer test at the first possible index
$`p_d=\min\{u\in\mathbb Z_{\ge0}:H_d(u)\ge M\}`$ uses the largest
qualifying $\ell$.
At fixed $p$ this is the unique cheapest reciprocal choice, since
$`a_d>d`$.

An optimizer must satisfy $B\ge M$ and $L\le k+1$ by comparison
with $k+1$ ones. Thus $1\le h\le k$. Also $`\ell<dh`$, since otherwise
```math
B\lt \tfrac32 h\ell\le\tfrac38(k+1)^2\lt C(k)
```
by AM–GM and $k\ge12$. Consequently $L$ increases strictly with $c$,
since $`h-\ell/Q^2>0`$, and
```math
p/\sqrt d=L(0)\lt L(c)\le k+1.                \tag{1}
```
We will force $p=p_d$ and test the bonus at $p-1$.

## 2. Rows $k\ge39$

**Label 2.** Throughout the stated range $ck\ge1.91$ in these rows.
Suppose $H_2(p-1)\ge M-3$. As $H_2(p-1)=\lfloor(p-2)^2/4\rfloor$,
```math
p\ge2+\sqrt{2k(k-1)-8}\gt \sqrt2\,k+6/5.
```
The last inequality follows by squaring for $k\ge39$. Meanwhile
the score formula and (1) give
```math
(\ell-1)^2\le(p-1)^2-4M
\lt (6-2\sqrt2)k,\qquad
\ell\lt 1+\sqrt{3.2k}\lt \sqrt2\,k/4\lt p/4 .
```
For the penultimate inequality divide by $k$ and check at 39.
Set $t=Q_2/\sqrt2$, so $t\ge1+c/4$ by squaring. Then
```math
L=\frac p{\sqrt2}\left(t-\frac{\ell}{p}(t-1/t)\right)
\gt  \frac p{\sqrt2}(1+c/8)
\gt  k+\frac{6}{5\sqrt2}+\frac{1.91}{8}\gt k+1 ,
```
since $`t-1/t<2(t-1)`$. Hence $`H_2(p-1)<M-3`$. This forces $p=p_2$
and leaves no qualifying fixed tail at the preceding index.

**Label 3.** No reciprocal list can win here for $c\ge1/20$.
Indeed let $A=a_3(1/20)=59/19$. Affordability at the left
endpoint implies $\ell\le(k+1)\sqrt A-hA$, so
```math
B\le h((k+1)\sqrt A-3/2)-(A-3/2)h^2
\le\frac{((k+1)\sqrt A-3/2)^2}{4(A-3/2)}\lt C(k)+1 .
```
For the last inequality use $`\sqrt A<141/80`$ and $z=k-39\ge0$.
The difference
```math
4(A-3/2)(C(k)+1)-\left(141(k+1)/80-3/2\right)^2
=\frac{12661z^2+484640z+416000}{121600}
```
is positive.

## 3. Rows 12 to 38

Here both ranges start at $c=1/20$. With $u=20d-1$ the necessary
budget test at that endpoint is
```math
(uh+19\ell)^2\le19u(k+1)^2 .
```
Together with $`B>C(k)`$ this leaves 76 lists, all with
$H_d(p-1)\le C(k)$. Thus $p=p_d$ for every target in the row
reached by such a list. Allowing the printed maximum fixed bonus
at $p-1$ leaves just $d=2$, $p=21$, $k=14$ and $M=92,93$.
Here is the complete integer check.

~~~python
def C(k):
    return k*(k-1)//2

def H(d,p):
    r = p%d
    return (p*(p-d)+r*(d-r))//(2*d)

count = 0
hits = set()
for d in (2,3):
    u = 20*d-1
    for k in range(12,39):
        for h in range(1,k+1):
            for l in range(d*h):
                B = d*C(h)+h*l
                if B <= C(k) or (u*h+19*l)**2 > 19*u*(k+1)**2:
                    continue
                count += 1
                p = d*h+l
                b = H(d,p-1)
                assert b <= C(k)
                bonus = ((3,2) if d==2 else (2,1,1))[(p-1)%d]
                for M in range(C(k)+1,min(B,b+bonus,C(k+1))+1):
                    hits.add((d,k,p,h,l,M))
assert count == 76
assert hits == {(2,14,21,h,21-2*h,M) for h in (8,9) for M in (92,93)}
~~~

At either target the cheapest reciprocal choice at 21 is $R_2(8,5)$.
At 92 the pair $`Q_2,Q_2`$ with twelve ones costs strictly less, since
$`6Q_2+5/Q_2\ge17/\sqrt2>12`$ by monotonicity for $Q_2\ge\sqrt2$.
This leaves only 93.

## 4. The extra correction at 93

The earlier label-2 test is $A_6$ with one copy of $Q_2$. Its price
is always above the selected label-3 test $B_3$ with six copies of
$Q_3$. Indeed write $a=a_2$, $b=a_3=2a-1$, $w=a/Q_3$.
The latter list costs $W=6Q_3+3w+1/w$ and scores 93 throughout
$`0<c<1`$, since $Q_3w=a$, $`1<w^2<a`$ and $`1<Q_3/w<a`$.
Dividing both prices by $Q_3$ gives
```math
\frac W{Q_3}=6+\frac{3a}{b}+\frac1a
\le\frac{17}{2}
\lt \sqrt{2/3}+6\sqrt{5/3}
\le\sqrt{a/b}+6\sqrt{(4a-3)/b}
=\frac{Q_2+6Q_5}{Q_3}.
```
The first expression decreases in $a\ge2$. The last increases,
since its derivative has the sign of $12\sqrt a-\sqrt{4a-3}$.
Thus removing the earlier test is harmless even below $1/20$.

By [the exact comparison at 93](../nearcritical/nine.md), §1,
$R_2(8,5)$ minimizes precisely for
```math
c_{93}\le c\le\frac{a_+-2}{a_+-1},\qquad
a_+=\frac{145+15\sqrt{65}}{128},
```
where $c_{93}=0.0620047014\ldots$ is obtained from the unique root
$a\ge2$ of $97a^4-216a^3+16a^2+33a+1=0$ by $c=(a-2)/(a-1)$.
At the left endpoint it ties with the label-3 test, and at the
right endpoint with fifteen ones. The comparison there covers
$`[1/20,1/8]`$. Below it the same polynomial is negative, giving
$`W<8Q_2+5/Q_2`$, and above it the reciprocal price exceeds 15 by
monotonicity. This proves the correction is necessary and completes
both assertions.
