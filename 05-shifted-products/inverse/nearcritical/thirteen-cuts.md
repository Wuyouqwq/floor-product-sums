# Seven near-unit high entries are impossible

Let $1/13\le c\le1/8$, $a_i=(i-c)/(1-c)$, $a=a_2$,
$f(v)=\lfloor(1-c)v+c\rfloor$ and $C(k)=\binom k2$.
Take a minimum-sum list for any prescribed lower bound on the score.
Remove zeros and remove the exact ones, retaining their incident
tight-edge weights. Suppose the remainder has sum below $p+1$,
$12\le p\le41$ an integer, and score $C(p)+g$, $g\ge1$.
For $g=1$ suppose also that its sum is at most $p-2+2\sqrt a$.

These hypotheses apply in the [finite reduction](moderate-shifts.md)
when testing for a strict improvement over the common offer. Indeed,
if the remainder scores $`A<p`$ against one and $m$ ones have been
removed, then $g\ge m+1$, so $g=1$ requires $m=0$.

**Proposition.** Among the remaining high entries $`x>1`$,

* at most six lie below $\sqrt{25/24}$,
* for each high $`d<y\le a_d`$ with integer $d\ge2$, at most six
  lie below $y/d$.

In particular one can prune a box as soon as seven nonunit highs have
upper bounds below $\sqrt{25/24}$. The second test applies, for instance,
when the seventh smallest high is certainly less than half an entry
known to lie in $`(2,a]`$. The proof uses only scalar bounds and a
small check of quadratic maxima.

## 1. An allowance for all rounding losses

Write $h,Q$ for the count and sum of the highs, and set
```math
j=\min(g,2),\qquad T=p+1-\tfrac9{125}[j=1],\qquad S=T-Q .
```
The actual low mass is strictly less than $S$ since
$`2\sqrt{15/7}-2<0.928`$. Put $\alpha=12/13$ and define
```math
\begin{aligned}
L&=\sum_{\text{high pairs}}\bigl(\alpha(xy-1)+1-f(xy)\bigr)
   +\sum_{\text{high-low pairs}}\bigl(xz-f(xz)\bigr),\\
D&=\sum_{\text{high }x}x\phi(x)+S,\qquad
\phi(x)=(12x-25/x)/13 .
\end{aligned}
```
All terms of $L$ are nonnegative. Expanding the score gives
```math
L+D/2\lt R=\frac6{13}Q^2+\frac{h^2}{26}-h+\frac S2+QS-C(p)-j . \tag{1}
```

Use the [tight-edge weights](../finite-method.md) summing to each
coordinate. Every high-high tight edge has product $P\ge25/12$,
hence $\phi(x)+\phi(y)=(12-25/P)(x+y)/13\ge0$. A high touching a
removed one tightly has value at least $a$. On a high-low edge add
one to the high contribution per unit of weight, using the $S$ term.
Since $\phi(1)=-1$ and $\phi(25/12)=1$, this gives
```math
D\ge\sum_{x\gt a} x,\qquad D\ge x(\phi(x)-1)\quad\text{for each high }x .
\tag{2}
```
For the first bound, a tight high pair with one entry above $a$ has
$P\ge19/6$, so its sum of $\phi$ values is at least
$`2/\sqrt{19/6}>1`$. With both entries above $a$ the sum is at least two.
For the second bound reserve every weight incident to the specified
vertex and bound its partner's contribution below by $-1$.

The [high-count inequality](finite-window.md) gives
$50h+24S\le37T$. Indeed each tight high pair has mean reciprocal
at most $(1+12/25)/2=37/50$. The same holds on the high side of
a high-one edge, and mixed high endpoints use mass below $S$ with
reciprocal at most one. For fixed $p,h,j$, (1) is a concave quadratic
in $S$ with vertex $(2T+13)/28$. Its maxima under the indicated
additional restrictions are as follows.

| Restrictions | Maximum of $R$ |
|---|---:|
| $h\ge8$ | $`11761/1456<8.08`$ |
| $h\ge10$ | $`10865/1456<7.463`$ |
| $`8\le h\le9,\ Q\le15`$ | $`95/13<7.463`$ |
| $`h\ge7,\ S\ge6`$ | $1/2$ |
| $`h\ge7,\ S\ge7`$ | $-4$ |

~~~python
from fractions import Fraction as F
from itertools import product

def maximum(h0, h1=41, qmax=42, smin=0):
    best = None
    for p, h, j in product(range(12,42), range(h0,h1+1), (1,2)):
        T = p+1-F(9,125)*(j==1)
        lo, hi = max(F(smin), T-qmax), (37*T-50*h)/24
        if lo > hi:
            continue
        S = min(hi, max(lo, (2*T+13)/28))
        Q = T-S
        R = 6*Q*Q/13 + F(h*h,26)-h + S/2 + Q*S - p*(p-1)//2 - j
        best = R if best is None else max(R,best)
    return best

for args in [(8,), (10,), (8,9,15), (7,41,42,6), (7,41,42,7)]:
    print(maximum(*args))
~~~

## 2. Splitting a high entry

Suppose $`d<y\le a_d`$ and choose seven highs $`x<y/d`$.
Here $h\ge8$ and (1)–(2) give $`y<5.1`$, since
$`5.1(\phi(5.1)-1)/2>8.08`$. It suffices to check $d=2,3,4,5$.

Replace $y$ by $d$ copies of $y/d-\epsilon$ with $`\epsilon>0`$
so small that all seven chosen entries are below the new value and
all floors have stabilized on the side $`\epsilon>0`$.
This saves mass and earns at least $C(d)$
new points inside the group. For each other entry $z$ put
```math
i=f((y/d-\epsilon)z),\qquad b=f(yz)-di.
```
Call $z$ a conflict if $`b>0`$. Since $`c>0`$ and the list is finite,
$i\ge\lfloor((1-c)yz+c)/d\rfloor$ for small $\epsilon$.
Thus $b\le d-1$. Removed ones never conflict, since $f(y)\le d$.
By minimality the positive $b$ sum to at least $C(d)+1$.

If $i=0$ at a conflict then $`z<1`$, all seven $`xz<1`$, and each
such pair contributes at least
```math
z\ge a_b/a_d\ge (8b-1)/(8d-1)\ge 7b/(8d-1)
```
to $L$. If $i\ge1$, then $`z\ge a_{di+b}/a_d>1`$ and
```math
z\ge\frac{13(di+b)-1}{13d-1},\qquad
\alpha(xz-1)+1-f(xz)\ge
\frac{12b-(d-1)(i-1)}{13d-1}. \tag{3}
```
Indeed the threshold ratio increases in $c$ here, and $f(xz)\le i$.
The seven chosen highs cannot themselves be conflicts, since
$`z\ge(13d+12)/(13d-1)>a_d/d`$ for $2\le d\le5$.

For $i\ge2$, $`z\ge(26d+12)/(13d-1)>15/7\ge a`$. Its $z/2$
from (2) covers the negative term in (3) for all seven pairs,
since $`z>i`$ and $`7(d-1)/(13d-1)<1/2`$. These charges are disjoint.
Hence $L+D/2\ge49(C(d)+1)/(8d-1)$, exceeding $8.08$ for $d\ge3$.

## 3. Two conflicts when $d=2$

Now $`R<7.463`$. For $h=8,9$ this follows from
$`Q<7(15/14)+15/7+5.1<15`$, using (2) on any additional high.
There are exactly two conflicts, each costing at least $49/15$,
since $b=1$. In fact neither can have $i\ge2$, as its contribution
including $z/2$ would be at least
```math
7(13-i)/25+(26i+12)/50\ge4.36 .
```
The two conflicts alone therefore use at least $98/15$ of $L$,
leaving less than $0.93$ for every other loss and $D/2$.
In particular there is no high above $a$ by (2).

Put $u=y/2\le15/14$ and $v=a/u\ge2$. Each high $`z<v`$ outside
the seven selected ones scores only one against each of them,
so contributes at least $7\alpha(z-1)$ to $L$. Consequently a
nonconflicting high below $v$ is less than $1.15$. A conflicting
high must have $i=1$, hence $z\ge38/25$ and its seven pairs cost
at least $7\cdot12/25=3.36$. Since $i=1$ implies $yz\le2a$
in the limit $\epsilon\downarrow0$, we have $z\le v$. Even at
$z=v$ all seven $`xz<a`$ still hold. Thus
$`7\alpha(z-1)<7.463-49/15`$ and $`z<1.67`$.

Such a conflicting high cannot have a tight edge of product $a$.
All other highs are either below $1.15$ or at least $38/25$,
so their products with it are strictly below $25/12$ or strictly
above $15/7$. Nor can it touch a removed one tightly. Its incident
weights therefore contribute at least $1.12z$ to $D$, using
$`2/\sqrt{19/6}>1.12`$ on high pairs and $`\phi(38/25)+1>1.12`$
on mixed edges. But
```math
3.36+49/15+0.56(38/25)\gt 7.463 .
```
This proves both conflicts are low.

Each conflicting low satisfies $`z<0.61`$ since its seven pairs
cost at least $7z$ in $L$. Any other low at most $1/u$ misses all
seven chosen highs, costing at least $7/a$ since it has a positive
edge. Hence every other low exceeds $1/u$. Let $\ell$ count these other
lows. Since $`S<6`$, $\ell\le6$ and
```math
S\gt \ell/u+2/a\ge14(\ell+1)/15\gt \ell .
```
Label the $n$ highs in $`[v,a]`$ by two and the others by one. The
label sum is $H=h+n\le Q$. Every high pair scores at most its
label product since $`1.15^2<a`$, $`1.15a<a_3`$ and $`a^2<a_5`$.
Thus high pairs earn at most $C(H)-n$. A low can meet each high
at most once, and the two conflicting lows can meet only twos.
With $r=p-H\ge\ell$ we obtain
```math
g\le C(H)-n+\ell h+2n-C(p)\le(1-r)n-C(r).
```
For $r\ge1$ this is impossible. At $r=0$ set $\Delta=Q-H$.
The actual low mass is below $1-\Delta$. Each high with label
$b$ is at most $b+\Delta$, so its entire score against the lows
is strictly below $(b+\Delta)(1-\Delta)\le b$. Summing the
integer bounds $b-1$ gives at most $n$ cross points, hence $g\le0$.

Finally suppose seven highs satisfy $`1<x<\sqrt{25/24}`$. A tight
high neighbor of any one of them would have $y=a_d/x$ for some
$d\ge2$. Since $a_d/d\ge25/24$, all seven would be below $y/d$,
which was excluded above. These highs have no tight edges to
removed ones either. Their entire mass would need support from the
lows, forcing $`S>7`$ in contradiction to (1). This proves both cuts.

## 4. A test for several highs below $\sqrt a$

More generally let $m$ highs satisfy $`1<x_i<\sqrt a`$ and put
$`E=\sum_i(x_i-1)`$, $`\theta=\{S\}`$. The first cut forces
$E\ge(m-6)_+(\sqrt{25/24}-1)$. With $S_0$ the actual low mass,
replace $L$ by $\bar L=L+Q(S-S_0)$ in (1). The inequality becomes
$\bar L+D/2\le R$. Just the pairs within this group and the
contributions of its rows against the lows give
```math
\bar L\ \ge\ \alpha(m-1)E+
 \theta\left(m-\frac{SE}{1-\theta}\right)_+ .
```
Indeed all internal scores equal one. The score against lows in a
row with $`x_i=1+e_i`$ is at most $\lfloor S\rfloor+ \lfloor\theta+Se_i\rfloor$, and $\lfloor\theta+z\rfloor\le z/(1-\theta)$ for $z\ge0$. Subtracting this estimate from $x_i S$
and summing proves the bound. Its minimum over any enclosing interval
for $E$ occurs at an endpoint or at $m(1-\theta)/S$ if included.
Without any bound on $E$ this still charges at least
$`\min\{m\theta,\alpha m(m-1)(1-\theta)/S\}`$.
