# Rational row ties from ten thousand

**Theorem.** Suppose $`C(k)<M\le C(k+1)`$, $k\ge10^4$, and $c$ is
rational with $`0<ck\le4`$. Among the prices selected by the
[seven-row rules](../seven-rows.md) no three distinct labels can tie,
even above the minimum. This assertion about the formulas does not
require a classification of all optimizers.

We give the changes to the [rational proof](rational-bounds.md).
Keep its notation, in particular $c=A/B$ in lowest terms,
$D_i=iB-A$, $`D_i=g x_i^2`$ for radicals in the common class, and
$\lambda=ck$. Its argument for one common class applies unchanged
since the secondary terms are below 100 and the prices exceed
$k\sqrt{1-c}$. Thus $g\le3$, $B\ge2500$ and $x_i\ge50$ for $i\ge3$.

## 1. Denominators

Use the denominator table in Section 1 of the rational proof.
When comparing the exceptional term $N/(g x_i)$ to a price
omitting index $i$, keep only the indices $l$ actually needed.
Each contributes a factor at most $`|i-l|`$ to the bound on $x_i$,
since $`\gcd(D_i,D_l)\mid |i-l|`$. The other denominators of the
exceptional price involve only adjacent indices, except that $G$
also uses index 1 and thus contributes a factor $`|3-1|=2`$.

Eliminate the indices in the following order. The column for the
other price bounds the product of its distance factors.

| $i$ | $\gcd(x_i,N)$ at most | Own extra factor | Other price | Bound on $x_i$ |
|---:|---:|---:|---:|---:|
| 3, reciprocal or $G$ | 4 | 2 | 6 | 48 |
| 4, reciprocal | 5 | 1 | 3 | 15 |
| 6, reciprocal | 7 | 1 | 4 | 28 |
| 5, reciprocal or low term at 5 | 7 | 1 | 3 | 21 |

For example the first product of 6 comes from indices 5 and 6.
After the first step $G$ is unavailable. At indices 3, 4 and 6
at most two labels can list the index, so an omitting price exists.
If all three list 5 in the last step, the labels are $1,2,5$,
with $T$ and the low version of $A$ at the first two. Their
difference forces $x_5\mid B$, impossible. This leaves precisely
the types in the last table of Section 1 of the rational proof.
Its integrality argument for $`w_i=W_i/x_i`$ still applies.

## 2. Wider error bounds

Retain $z=gk/B$, $y_i$ and the functions $F_i(z)$ of Section 2
there. For $P$ keep the exact upper bound $F_1(z)$. For all other
remaining types we claim
```math
-.105\lt \frac{t_i^2-2M}{k}-F_i(z)\lt .075 .
```
The selected index $p$ satisfies $`|p-\sqrt i\,k|<6`$. Indeed it is
$p_i$ or $p_i-1$, where the first baseline index $p_i$ lies between
$i/2+\sqrt{2iM}$ and $\lceil i/2+\sqrt{2iM+i^2/4}\rceil$ by the
formula for $H_i$. Thus for $`A_a,E_a`$ the main count differs from
$k/\sqrt i$ by less than 20. The $600/k$ error estimates there for
these types and $V$ give the claim.

For an integer row let $\nu$ be the sum of labels below $i$, $J$
the internal score of its nonunit residual word, $e$ the excess
score over $M$, and $u=W_i/(i-1)$. The [38 words](../stability/uniform-catalogue.md)
give $J\le30$ (maxima $0,0,1,29,30$ in order of increasing row).
By equation (3) of the rational proof and $`H_i(p-1)<M`$,
```math
\nu(\nu-i)\lt 2p-i-1+2iJ,\qquad
\nu\lt 2.35\sqrt k .
```
For $i=2,3$ the latter constant can be replaced by $1.70,1.90$
respectively, by the same quadratic. There are main entries.
Splitting one into $i$ units gives $`0\le e<\nu`$ as before. Thus
$`0<u\le\nu`$, $w_i\ge1$, and $`y_i/z=u^2/((i-c)k)<3/2`$.

When $\nu\ge37$, use the empty word at the same index with
$\nu-i$ unit labels and one more main entry. The score changes
by $\nu-i-J\ge0$, so maximality of $W_i$ implies $u\ge\nu-i$.
This gives the sharper upper estimate needed here.

In the squared-price expansion of Section 2 the error is
```math
\frac{\nu^2-u^2}{ik}+\frac{2e-\nu-2J}{k}
-\frac{2cpW_i}{i^2k}+R,\qquad |R|\lt .002 .
```
Indeed, the contribution from replacing $p/k$ by $\sqrt i$ in
$p/k-\lambda(p/k)^2/i^2$ is below $12/k$, since the derivative
has magnitude below 2. The other two terms in $R$ are
$-cy_i/(iz)$ and $c^2W_i^2/(i^2(i-c)k)$, bounded in magnitude by
$.0003$ and $1.5c^2$. Since $`2cp(i-1)/i^2<3.1`$, the error is above
$`-.002-4.1\nu/k-60/k>-.105`$. It is below $.002+3\nu/k$ for
$\nu\ge37$ and below $.002+(36^2/2+36)/k$ otherwise. This proves
both bounds.

## 3. Check for triples containing an integer row

Run the short Python check of Section 3 of the rational proof with
the following edits. Before the loops define

~~~python
def local(rad,A,g,m):
    S = {(g*x*x+A)%m for x in range(m)}
    return any(gcd(gcd(A,B),m)==1 and all(d*B%m in S for d in rad)
               for B in range(m))
~~~

Immediately before `choices = ...` insert the following test for
a common residue of $B$ in $dB=g x_d^2+A$ at every required radical.

~~~python
if not all(local(rad,A,g,m) for m in (16,9)):
    continue
~~~

Replace the rejection test in `search` by

~~~python
if (lo > hi+F(181,1000) or
    (ts[0]=='P' and lo > value(0,l)+F(106,1000))):
    return False
~~~

The two allowances cover $.105+.075$ and $.105+0$ respectively,
with room for the same radical rounding. Replace the final assertions
by

~~~python
assert nodes == 402
assert left == [((1,2,5),(t,u,'I'),1,1,(0,int(u=='I'),1))
                for t in ('P','V') for u in ('I','A5','A6')]
~~~

In all six cases $`x_2^2=2x_1^2+1`$ forces $x_1$ even, and
$`x_5^2=5x_1^2+4`$ then forces $4\mid x_1$ modulo 16. Thus
$`W_5=x_5\equiv2\bmod4`$, whereas the two row-5 words give
$W_5=4\ell$ or $4\ell+5$.

## 4. Triples without an integer row

The labels are $1,2,5$, with $g=1$ and types $`A_a,E_b`$ at 2 and 5.
Set $Y=m_2-b$ and $X=m_5-a$. The equal prices imply $`Yx_2=Xx_5`$.
Since $`\gcd(x_2,x_5)^2\mid3`$, write $Y=Lx_5$, $X=Lx_2$ with
$L$ a positive integer. The row-5 score is exactly $M$ and row 2
scores $M+\epsilon$ with $`\epsilon\in\{0,1\}`$ by the bonus order.
Subtracting twice the scores gives
```math
2Y^2-5X^2+uY-vX=2\epsilon,\qquad
u=4b-2+6a,\quad v=10a-5+6b .
```
The quadratic part is $`3AL^2>2`$. Hence $`v/u>x_5/x_2>\sqrt{5/2}`$,
leaving only $a=6,b=3$ among the four pairs.

Put $t=6$ for $P$ and $t=2$ for $V$. Modulo $x_1$ let $`s=x_5/x_2`$,
valid since $`\gcd(x_1,x_2)=1`$. We have $s^2=4$ and the common
price gives $Y=sX=-ts-3$. The same reduction as in Section 4 of
the rational proof yields $x_1\mid f(2)f(-2)$, where
```math
f(s)=3(ts+3)^2-(46s-73)s(ts+3)-8\epsilon.
```
Indeed substitute $Y=sX$, multiply the score equation by $s^2$,
then reduce modulo $s^2-4$ and multiply the linear remainder by
its value at $-s$. For $(t,\epsilon)=(6,0),(6,1),(2,0),(2,1)$ the
absolute products are $337365,310885,39627,41275$. Finally
$x_1\ge50$, $`0<x_2^2-2x_1^2=A\le x_1^2/2499`$ by $c\le1/2500$,
and $`4x_2^2-3x_1^2=x_5^2`$. The following 168 tests rule this out.

~~~python
from math import isqrt
count = 0
for N in (337365,310885,39627,41275):
    for x in range(50,N+1):
        if N%x: continue
        for y in range(isqrt(2*x*x)+1, isqrt(2*x*x+x*x//2499)+1):
            count += 1
            v = 4*y*y-3*x*x
            assert isqrt(v)**2 != v
assert count == 168
~~~
