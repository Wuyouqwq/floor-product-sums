# An effective exclusion of rational three-row ties

**Theorem.** Let $C(k)=\binom k2$, $`C(k)<M\le C(k+1)`$, $k\ge10^{12}$.
For every rational $`c>0`$ with $ck\le4$, no three distinct prices in
the [seven-row construction](../seven-rows.md) coincide. The assertion
includes ties above the lower envelope. Here a price means the selected
candidate in a row, with all its internal cost comparisons already made.

This proves the rational part of the [three-row theorem](row-ties.md)
using just elementary arithmetic and the finite rational check below.
The final case, where every scaled price has no denominator, uses a
divisibility argument at the modulus belonging to row 1.

## 1. Common radicals and denominators

Suppose three prices coincide. Write
```math
c=A/B,\quad (A,B)=1,\quad D_i=iB-A,\qquad r_i=\sqrt{i-c}.
```
Thus $B\ge k/4$, $D_i\ge k/4-1$, $\gcd(B,D_i)=1$ and
$`\gcd(D_i,D_j)\mid |i-j|`$ for $i\ne j$.
Use the price types in [Section 1 of the three-row theorem](row-ties.md).
Their principal terms have radicals $r_i$ for the respective row indices
$i$. The other radical terms, if any, have total size below 100 by the
displayed short tails there. Each price exceeds $k\sqrt{1-c}$ by the
sampling bound. Thus the principal $D_i$ have a common square class by
[independence of distinct squarefree radicals](../finite-method.md).

Every secondary term must belong to this class too. Otherwise each of
the three prices has two classes, so their labels lie in $`\{1,2,3,5\}`$,
with row 3 necessarily of type $G$ if present. If 5 is present, at
least one of 1 and 2 is present, but its secondary term already has
the principal class of 5. Without 5 the labels are $1,2,3$, and
$`D_1D_2D_3`$ has the principal class, again leaving only one class
for row 3.

Write $`D_i=g x_i^2`$ with $g$ squarefree for every individual radical
in this class. In particular $g$ divides every difference between
principal labels, since $\gcd(g,B)=1$. Three distinct labels between
1 and 7 give $g\le3$ and $`x_i>280000`$.
Scale all prices by $\sqrt{B/g}$, so each such $r_i$ becomes $x_i$.
Each denominator divides $g$ times the product of the $D_l$ at
the indices in the last column below. The middle column gives the
fractional terms, with integer summands omitted.

| Type | Terms that may need denominators | Indices |
|---|---|---|
| Pure row 1, $V$, or $A,E$ without the low entry | none | none |
| Integer row $i$ | $`-BW_i/(g x_i)`$ | $i$ |
| Reciprocal row $i$ | $`aD_{i-1}/(g x_i)+j x_iD_1/D_{i-1}`$ | $i-1,i$ |
| $G$ | $`x_3\sqrt{D_1D_2}(1/D_1+2/D_2+1/D_3)`$ | $1,2,3$ |
| $T$ or $A,E$ with the low entry | $`D_l/(g x_5)`$, $l=3$ for $T$, $l=2$ otherwise | 5 |

For $G$, $`\sqrt{D_1D_2}`$ is an integer by the common-class condition.
In the reciprocal formula $a\le7$. In an integer row let $`p_i,n_i`$
be the sum and count of the labels, and $`W_i=i n_i-p_i`$.

For a reciprocal row take its index $i$, for $G$ take $i=3$, and
for the last line take $i=5$. In each case one term is $N/(g x_i)$,
with $\gcd(x_i,N)\le7$. Indeed the three possible numerators are
$aD_{i-1}$, $`\sqrt{D_1D_2}`$ and $D_l$ respectively.
If either other price omits index $i$, clear denominators against
that price to get
```math
x_i\mid N\prod_{1\le l\le7,\ l\ne i} D_l .
```
It follows that $x_i\le7(i-1)!(7-i)!\le840$ for $3\le i\le6$,
impossible. Thus each of the three prices must list index $i$.
For $i=3,4,6$ at most two distinct labels can list it, eliminating
$G$ and the corresponding reciprocal rows. Now all three can list 5
only at labels $1,2,5$, with $T$ at 1 and $A$ with the low entry
at 2. But subtracting those two prices gives $`x_5\mid D_3-D_2=B`$,
also impossible.

The types left are exactly the following.

| Label | Possible types | Price in original units |
|---:|---|---|
| 1 | $P,V$ | $(k+1)r_1$ or $`(k-8)r_1+4r_5`$ |
| $i=2,3,5,6,7$ | $I$ | $`(p_i-cn_i)/r_i`$ |
| 2 | $`A_5,A_6`$ | $`m_2r_2+a r_5`$ with $a=5,6$ |
| 5 | $`E_3,E_4`$ | $`m_5r_5+a r_2`$ with $a=3,4$ |

## 2. The integer constraint and a uniform price estimate

In an integer row put $`w_i=W_i/x_i`$. Set $w_i=0$ for every other
type. Each scaled price is an integer minus $Bw_i/g$.
Equality implies $`w_i-w_j\in g\mathbb Z`$, since the denominators
of the $w_i$ and $g$ are coprime to $B$. Thus every $w_i$ is an
integer if a noninteger type is present. If all three are of type
$I$, their common reduced denominator divides all three $x_i$.
Its square divides the gcd of the differences of the three labels,
which is at most three. So again all $w_i$ are integers.

Write
```math
z=gk/B,\qquad \lambda=ck=Az/g,\qquad
y_i=\begin{cases} w_i^2/(i-1)^2 &\text{type }I,\\
                  0 &\text{otherwise}.\end{cases}
```
For a price $t_i$ compare the common quantity $(t_i^2-2M)/k$
with the functions
```math
F_i(z)=C_i-\frac{Az}{ig}+\frac{y_i}{z}.
```
Use the following constants.

| Type | $C_i$ |
|---|---|
| $I$ | $\sqrt i$ |
| $`A_a,E_a`$ | $(1-6a/i)\sqrt i+2a\sqrt{10/i}$ |
| $V$ | $8\sqrt5-15$ |
| $P$ | $3$ |

For $P$ only the upper bound $`(t_1^2-2M)/k\le F_1(z)`$ is asserted,
immediate from $`M>C(k)`$. For all other types we have
```math
\left|(t_i^2-2M)/k-F_i(z)\right|\lt 0.0004 .       \tag{1}
```
In every integer row
```math
w_i\ge1,\qquad y_i/z\lt 3/2.                \tag{2}
```

### Numerical margins for (1) and (2)

For type $I$ write $p=p_i$, $W=W_i$. Use one of the 38 profiles
of the seven-row construction, taking the word of labels between
2 and $i-1$ to have sum $q$ and length $s$, with internal score $J$.
Write $\nu=q+\ell$ including the unit labels. By the table $q\le48$,
$s\le8$ and $J\le196$. Let the excess over $M$ be $e\ge0$.
Direct counting gives
```math
2(M+e)=\frac{p(p-i)-\nu(\nu-i)}{i}+2J,\qquad
W=(i-1)\nu-i(q-s).                                         \tag{3}
```
The chosen index is the first baseline index or its predecessor,
so $`|p-\sqrt i\,k|<11`$ by the [seven-row bounds](../seven-rows.md)
and $`M>H_i(p-1)`$. Hence
$`H_i(p)-M<\lfloor(p-1)/i\rfloor\le k/\sqrt i+5`$.
Equation (3) gives
```math
\nu\le i/2+\sqrt{2\sqrt i\,k+402i+i^2/4}
      \lt \sqrt{2\sqrt i\,k}+4\lt 2.31\sqrt k .
```
There are main entries. Replacing one by $i$ unit labels loses $\nu$
points and saves positive cost in this very profile, so $`0\le e<\nu`$.
This forces $`\nu>0`$ and $`W>0`$. Since $0\le\nu-W/(i-1)\le96$,
```math
y_i/z=\frac{W^2}{(i-1)^2(i-c)k}
         \le\frac{\nu^2}{(i-c)k}\lt 3/2 .
```
Squaring $t_i=(p(i-c)-cW)/(i\sqrt{i-c})$ gives
```math
\frac{t_i^2-2M}{k}
 =\frac p k-\frac{\lambda p^2}{i^2 k^2}
  +\frac{\nu^2}{ik}-\frac{\nu+2J-2e}{k}
  -\frac{2cpW}{i^2 k}+\frac{c^2W^2}{i^2(i-c)k}.
```
Replacing the first two terms by $\sqrt i-\lambda/i$ costs at most
$81/k$. Replacing $\nu^2/(ik)$ by $y_i/z$ costs at most
$222/\sqrt k+3/k$. The remaining terms have total absolute value
below $92/\sqrt k+392/k+400/k^2$ using $`W<14\sqrt k`$ and $`p<3k`$.
This proves (1).

For $`A_a,E_a`$ put $j=10/i$, $m=m_i$. Their scores are
$iC(m)+3am+jC(a)=M+e$ with $0\le e\le2$ by the bonus table.
Their indices $im+3a$ give $`|m-k/\sqrt i|<20`$.
Expand
```math
t_i^2-2M=im+ja+2am(\sqrt{(i-c)(j-c)}-3)-c(m^2+a^2)+2e.
```
Using $`|\sqrt{(i-c)(j-c)}-\sqrt{10}|\le2c`$ gives an error
below $600/k$ in (1). For $V$ use $M=C(k)+2$ and expand
$`((k-8)r_1+4r_5)^2`$ to obtain the stated constant with the same
error bound.

## 3. Triples containing at least one integer row

By (2) the whole search fits within
```math
\frac23\max_i y_i\le z\le\frac{4g}{A},\qquad
A\le6g(i-1)^2,\qquad w_i^2\le6g(i-1)^2/A
```
for each integer row $i$. For every individual radical in the common
class we also need $g x_i^2\equiv-A\pmod i$.
These tests leave 6875 tuples before interval subdivision.
All $F_i$ decrease in $z$. On $`[l,r]`$ a necessary test is that the
largest $F_i(r)$ over non-$P$ types be at most the smallest $F_i(l)$
over all three types plus $0.001$. This allowance includes both
errors in (1) and the downward rounding of each square root to
ten decimal places, which changes every $C_i$ by less than $10^{-8}$.
Using closed halves at each split retains both endpoints.

The code below leaves just two tuples. Both have $P$ at 1,
$A_5$ or $A_6$ at 2, type $I$ at 5 and $g=A=w_5=1$.
Then $`x_2^2=2x_1^2+1`$ makes $x_1$ even modulo 4, while
$`x_5^2=5x_1^2+4`$ forces $x_1\equiv0\bmod4$ by reducing modulo 16.
Thus $`W_5=x_5\equiv2\bmod4`$. But row 5 of the 38 profiles has only
the empty word and $23$, giving $W_5=4\ell$ and $4\ell+5$ respectively.
This contradiction eliminates both tuples. The argument uses only
the one chosen profile, even when other words tie it.

~~~python
from fractions import Fraction as F
from itertools import combinations, product
from math import gcd, isqrt

def root(i):
    return F(isqrt(i*10**20), 10**10)

def constants(i, t):
    if t == 'P':
        return F(3)
    if t == 'V':
        return 8*root(5)-15
    if t == 'I':
        return root(i)
    a = int(t[1])
    return (1-F(6*a, i))*root(i)+2*a*root(10//i)

def check(ds, ts, A, g, ws):
    y = [F(w*w, (d-1)**2) if w else F(0) for d,w in zip(ds,ws)]
    C = [constants(d,t) for d,t in zip(ds,ts)]
    def search(l, r, depth):
        def value(i, z):
            return C[i]-A*z/(g*ds[i])+y[i]/z
        lo = max(value(i,r) for i in range(3) if ts[i] != 'P')
        hi = min(value(i,l) for i in range(3))
        if lo > hi+F(1,1000):
            return False
        if depth == 0:
            return True
        mid = (l+r)/2
        return search(l,mid,depth-1) or search(mid,r,depth-1)
    return search(2*max(y)/3, F(4*g,A), 16)

types = {1:('P','V'), 2:('I','A5','A6'), 5:('I','E3','E4')}
left = []
nodes = 0
for ds in combinations((1,2,3,5,6,7),3):
    for ts in product(*(types.get(d,('I',)) for d in ds)):
        D = {d for d,t in zip(ds,ts) if t == 'I'}
        if not D:
            continue
        rad = set(ds)
        if 'V' in ts:
            rad.add(5)
        if any(t[0] in 'AE' for t in ts):
            rad.update((2,5))
        for g in (1,2,3):
            if any((d-ds[0])%g for d in rad):
                continue
            for A in range(1,6*g*(min(D)-1)**2+1):
                if gcd(A,g)>1:
                    continue
                if any(not any((g*x*x+A)%d == 0 for x in range(d)) for d in rad):
                    continue
                choices = [range(1,1+isqrt(6*g*(d-1)**2//A))
                           if d in D else (0,) for d in ds]
                for ws in product(*choices):
                    if any((w-ws[0])%g for w in ws):
                        continue
                    nodes += 1
                    if check(ds,ts,A,g,ws):
                        left.append((ds,ts,A,g,ws))
assert nodes == 6875
assert left == [((1,2,5),('P',t,'I'),1,1,(0,0,1)) for t in ('A5','A6')]
~~~

## 4. Triples without a denominator

The only remaining labels are $1,2,5$ and the only types at $2,5$
are $`A_a,E_b`$. Equality of their prices and (1) imply
```math
|C_2-C_5-0.3\lambda|\lt 0.001 .
```
The two possible constants at 2 lie within $0.00001$ of
$2.56169,2.79119$ respectively, and those at 5 within $0.00001$
of $2.67150,2.81665$. Hence $a=6,b=3$ and
$`0.395<\lambda<0.403`$. If row 1 uses $V$, equality also requires
$`|C_2+\lambda/2-(8\sqrt5-15)|<0.001`$. The left side exceeds $0.09$.

It remains to exclude the pure price $(k+1)r_1$. Here $g=1$.
Write $`X=m_5-6,\ Y=m_2-3`$. Equating prices gives
```math
Yx_2=Xx_5,\qquad (k+1)x_1=(Y+3)x_2+6x_5.         \tag{4}
```
The row-2 score is $Y^2+23Y+135$. It exceeds $M$ by
$`\epsilon\in\{0,1\}`$ because the bonus three follows a cheaper
bonus one. The row-5 score $(5X^2+73X+270)/2$ equals $M$ since
the bonus two in residue four follows a cheaper bonus one. Thus
```math
2Y^2+46Y-5X^2-73X=2\epsilon.              \tag{5}
```

Work modulo $x_1$. We have $`\gcd(x_1,x_2)=1`$. Put $`s=x_5/x_2`$
in this residue ring. Since $`x_5^2=4x_2^2-3x_1^2`$ we have $s^2=4$.
Equations (4) give $Y=sX=-6s-3$. Substituting $Y=sX$ into (5),
multiplying by $s^2$ and then replacing $sX$ gives
```math
3(6s+3)^2-(46s-73)s(6s+3)-8\epsilon=0\pmod{x_1}.
```
Reducing the left side by $s^2=4$ makes it a linear polynomial
$a+bs$. Multiplication by $a-bs$ shows that $x_1$ divides
$a^2-4b^2$, the product of the evaluations at $s=2,-2$. Hence
```math
x_1\mid (105-8\epsilon)(3213-8\epsilon).
```
The product is positive and at most $337365$, but
$x_1^2=B-A\ge k/4-1$. This contradiction concludes the proof.
