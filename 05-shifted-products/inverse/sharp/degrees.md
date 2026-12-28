# A switch of algebraic degree sixteen

**Theorem.** For every integer target $M\ge1$, every change of
winning price formula for $S_c(M)$ on $`0<c<1`$ has algebraic
degree at most **16** over $\mathbb Q$. This is sharp. The sharp
bound for switches internal to label 1 is **4**.

Count a switch between distinct analytic prices, including a switch
to the ones. Several partitions giving a single price do not
constitute a switch.

## 1. The degree bound before checking which prices win

Use the [all-target formula](../all-targets.md) and put $u_i=i-c$.
The square of each price in **original** units has the form
```math
\frac{A+\sqrt B}{D},\qquad
\deg D=r,\quad \deg A\le r+1,\quad \deg B\le2r+2 .
```
Call the price mixed if $B\ne0$. Direct substitution gives these
upper bounds on $r$.

| Prices | $r$ |
|---|---:|
| Ones, integer tests | 1 |
| $`B_s,D_s`$ including label 4, and the exceptional list at 213 | 3 |
| Mixed stable tests, $`A_s,E_{s,v}`$ | 1 |
| Mixed $G$ | 3 |

In particular $A_6$ has $r=0$, being a sum of multiples of
$\sqrt{u_2}$ and $\sqrt{u_5}$. For $M\le66$ the tables through
[21](../nearcritical/small-budgets.md), [36](../plusone/early-jumps.md)
and [66](../plusone/ninth-row.md) give $r\le3$, with only
$J_9$ mixed and then $r=0$.

For two prices with denominator degrees $r,s$ and $b$ mixed prices
among them, the degree bound is $2^b(r+s+1)$. Indeed clear
denominators in the difference of squares and multiply its distinct
algebraic conjugates over $\mathbb Q(c)$. Each has growth at infinity
of order at most $r+s+1$. The product is a nonzero polynomial since
the difference is nonzero and integral over $`\mathbb Q[c]`$.
It vanishes at a tie. This also works with dependent radicals.
Thus the only risk of exceeding 16 is $G$ against another mixed test.

Within label 1 cancel the common ones before squaring. The comparison
of the two nonconstant normalized branches then has the form
$`a\sqrt{u_1}+b\sqrt{u_i}=L/\sqrt{u_j}`$ in original units with
$L$ linear. Squaring twice gives degree at most four. Comparison
with the ones gives at most two. For sharpness take $M=C(400)+1$.
On $`.010<c<.011`$ [stability](../stable-formula.md) applies and
the [first jump](../plusone/first-jump.md) switches at the root of
```math
f(c)=-9+897c-554c^2+115c^3-8c^4 .
```
This quartic is irreducible modulo 5, as $\gcd(f,c^{25}-c)=1$
there.

## 2. Which mixed prices can tie with $G$ at the minimum?

**Only $A_6$ can.** Here use normalized prices $T$. The index for
$G$ is $3m$, so $M=3C(m)+2$, $m\ge8$, $`k<\sqrt3m`$.
The tail costs $`2v+1/v+\sqrt{a_2a_3}`$ with $`v=Q_3/Q_2>1`$
increasing. Thus $`T_G(0)>\sqrt3m>k`$ and
```math
T'_G\ge\frac{m-3}{(1-c)^2 Q_3}\ge\frac{m-3}{\sqrt3}.
```
In particular $T_G\le k+1$ implies $`c<1/2`$.

For $`k<1000`$ the check below finds 19 values of $m$ with another
mixed test. In each case either $T_G(0)\ge k+1$ or a cheaper
integer test at label 2 stays cheaper. Indeed, for $h$ copies of
$Q_2$ and any number of reciprocals its derivative is at most
$h/(2(1-c)^2 Q_2)$. Use $`Q_3^2/Q_2^2\le5/3`$ and the checked
$`5h^2<12(m-3)^2`$.

For $k\ge1000$ put $L=\sqrt{2M}$. For any $G,A,E$ in the lookup
write $T(0)=L+\gamma-\epsilon$. If its index is $p$ with residue
$r$ and $g=M-H_d(p)$, then
```math
\epsilon=L-\sqrt{L^2+d/4-r(d-r)/d-2g}\in[0,.0031).
```
This follows from $1\le g\le3$ and $`L>k-1/2`$. The constants are
```math
\begin{aligned}
 \gamma_G&=\sqrt3/2+(7\sqrt2-9)/\sqrt3\in(1.3853,1.3854),\\
 \gamma_{A_s}&=\sqrt2/2+s(\sqrt5-3/\sqrt2)
       +\mathbf1_{s\le4}(2/\sqrt5-1/\sqrt2)\lt 1.354\quad(s=3,4,5),\\
 \gamma_{E_{s,v}}&=\sqrt5/2+s(\sqrt2-3/\sqrt5)
       \quad(\lt 1.336\text{ for }s=3,\ \gt 1.408\text{ for }s=4).
\end{aligned}
```
Hence $`T_G(0)>k+.882`$ and $`T'_G>.331k`$. Affordability forces
$`kc<.36`$.

At $j=1,2$ label 4 starts at $k+1/2+j/6$. This test, as well
as $`A_3,A_4,A_5,E_{3,v}`$ whenever present, starts more than $.028$
below $G$. Each has logarithmic derivative at most $.401$ up to
$c=.001$, by substituting $`Q_i'/Q_i=(i-1)/(2u_i u_1)`$ in each
entry. Starting below $k+1$, its increase up to $c$ is at most
$.403kc$. Thus it stays cheaper since $`(.403-.331)\cdot.36<.028`$.
This excludes even the stable alternatives from a winning tie with
$G$, since label 4 is present whenever they are.

Finally $E_{4,v}$ starts above $G$. Its main terms alone give
derivative at least $.4(k-7)$ since its tail costs less than 7 at
zero and all terms increase. While affordable,
$`T'_G\le.334T_G+.251\sqrt{a_2a_3}<.336k`$, using the same
logarithmic derivatives. So $E_{4,v}$ stays above $G$.

## 3. A winning $G\to A_6$ crossing

Starting at $(x,y)=(3,3)$ iterate
$(x,y)\mapsto(5x+4y,6x+5y)$ **31 times**. This preserves
$3x^2-2y^2=9$. Set $m=(x+1)/2$, $h=(y+1)/2$. Take
```math
M=3C(m)+2=2C(h)+3
=148350583092469881773780559230274904214896548035387357759404325.
```
The two indices $3m,2h$ select $G,A_6$. In original units the
prices are
```math
(m-3)\sqrt{u_3}+\frac{u_1u_2+2u_1u_3+u_2u_3}{\sqrt{u_1u_2u_3}},
\qquad (h-9)\sqrt{u_2}+6\sqrt{u_5}.
```
The exact check gives strictly winning labels 3 and 2 respectively
at $kc=.122922,.122923$. By [descent](all-paths.md) these adjacent
labels switch once between the endpoints.

Write the squared first price as $(A+\sqrt B)/D$. Put
$t=h-9$, $`a=A-D(t^2u_2+36u_5)`$ and $`e=144t^2D^2u_2u_5`$.
The switch satisfies
```math
P=(a^2+B-e)^2-4a^2B=0 .
```
Modulo 13 its coefficients in increasing order are
$(12,5,1,3,7,3,6,2,12,9,7,11,3,0,0,5,1)$.
The check verifies $c^{13^{16}}=c\bmod P$ and
$\gcd(P,c^{13^8}-c)=1$ over this field. Every irreducible factor
has degree dividing 16 but not dividing 8, proving irreducibility.
Thus the actual switch has degree 16.

Run the following in this directory with assertions enabled, using
[all_paths.py](all_paths.py) and [count_below.py](count_below.py).

~~~python
from all_paths import early, point
from count_below import C, row, price, add, mul, sq, u

count = 0
for m in range(8, 578):       # 3*C(578)+2 > C(1000)
    tests = early(3*C(m)+2)
    if not any(w[0] in 'AE' or d == 1 and w != 'P'
               for d, p, w, N in tests):
        continue
    count += 1
    G, = (z for z in tests if z[2] == 'G')
    if point(G, tests[0], 0, 1) < 0:
        I, = (z for z in tests if z[0] == 2)
        _, p, w, N = I
        assert w == 'I' and point(I, G, 0, 1) < 0
        assert 5*(p-N)**2 < 12*(m-3)**2
assert count == 19

x = y = 3
for _ in range(31):
    x, y = 5*x+4*y, 6*x+5*y
m, h = (x+1)//2, (y+1)//2
M = 3*C(m)+2
assert M == 2*C(h)+3
tests = early(M)
G, Y = (3, 3*m, 'G', 0), (2, 2*h, 'A6', 0)
for z, j in ((G, 122922), (Y, 122923)):
    assert z in tests
    assert all(point(z, w, j, 10**6*row(M)) < 0 for w in tests if w != z)

A, B, D = price(G)
t = h-9
a = add(A, mul(-t*t, D, u[2]), mul(-36, D, u[5]))
e = mul(144*t*t, sq(D), u[2], u[5])
P = add(sq(add(sq(a), B, mul(-1, e))), mul(-4, sq(a), B))
F = tuple(i % 13 for i in P)
assert F == (12,5,1,3,7,3,6,2,12,9,7,11,3,0,0,5,1)

def rem(a, b):
    a = [v % 13 for v in a]
    while a and not a[-1]:
        a.pop()
    while len(a) >= len(b):
        q = a[-1]*pow(b[-1], -1, 13)
        for i in range(1, len(b)+1):
            a[-i] = (a[-i]-q*b[-i]) % 13
        while a and not a[-1]:
            a.pop()
    return tuple(a)

r = (0, 1)
for i in range(1, 17):
    r = rem(mul(*([r]*13)), F)
    if i == 8:
        a, b = F, rem(add(r, (0, -1)), F)
        while b:
            a, b = b, rem(a, b)
        assert len(a) == 1
assert r == (0, 1)
~~~
