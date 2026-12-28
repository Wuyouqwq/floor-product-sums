# The sharp concave power of the unnormalized price

Fix a positive integer $M$. Let $S(c)=S_c(M)$ be the minimum
**original** sum for a score of at least $M$ in the
[all-target theorem](../all-targets.md). Put $u_d=d-c$ and
```math
\gamma=\frac{252\sqrt5-359}{121}=1.6899928126\ldots .
```

**Theorem.** On $`0<c<1`$ the function $S$ is strictly decreasing
and strictly concave. More precisely, the positive exponents for
which $S^\alpha$ is strictly concave for **every** $M$ form exactly
the interval $`(0,\gamma]`$. The single target **38** rules out every
larger exponent.

On each smooth piece we have the sharp bounds
```math
\frac1{2u_7}\lt -\frac{S'}S\le\frac1{2u_1},\qquad
\frac1{4u_7^2}\lt -\frac{S''}S\le\frac1{4u_1^2},\qquad
-\frac{SS''}{(S')^2}\gt \gamma-1.                                \tag{1}
```
The same bounds hold for one-sided derivatives taken along the
adjacent pieces, allowing equality in the last bound at the end
of a piece. The slope of $S$ can only jump down. In particular
for $`0\le c<c'<1`$,
```math
\sqrt{\frac{1-c'}{1-c}}\ \le\ \frac{S(c')}{S(c)}
\lt \sqrt{\frac{7-c'}{7-c}} .
```
Strict decrease and the concavity assertions extend by continuity
to the closed interval with endpoint values $S(0)$ and $S(1)=0$.

There is a further distinction between the sharp uniform power
and the square.

* For $`\gamma<\alpha<2`$ only finitely many targets fail concavity.
* At $\alpha=2$ the targets failing concavity have natural density
  $0.5113060758\ldots$. Up to a set of density zero the other
  targets have an affine square.
* For $`\alpha>2`$ concavity fails at every target.

## 1. How to test a price

The formula is a minimum of finitely many analytic prices. For
the short tables below we take the prices for the value, omitting
extra lists whose only role is to realize the same price.
There are finitely many switches since the functions are algebraic.
Identical prices can be kept just once. At a switch the incoming
slope is at least the outgoing slope, by subtracting the two
functions on either side. This also holds after taking a positive
power. On an open piece,
```math
(S^\alpha)''=\alpha S^{\alpha-2}\big(SS''+(\alpha-1)(S')^2\big).
```
Thus (1) proves strict concavity up to $\gamma$, including across
switches. The ratio bounds follow by integration. Continuity at
zero follows from $`\sqrt{1-c}\,S(0)\le S(c)\le S(0)`$, and at one
from the all-equal construction.

For any positive price $f$ write $D(f)=-ff''/(f')^2$.
The bounds in (1) pass to sums of positive prices satisfying
them. The first two ratios are weighted averages. For the third
use $`\sum (f_i')^2/f_i\ge(\sum f_i')^2/\sum f_i`$.
Positive multiples are harmless.

The main building block has $x=d-c$ and constants $`N>0,W`$,
```math
f=N\sqrt x-W/\sqrt x,\qquad z=\frac{W}{Nx}.
```
For $`|z|<1`$,
```math
-\frac{f'}f=\frac{1+z}{2x(1-z)},\qquad
-\frac{f''}f=\frac{1+3z}{4x^2(1-z)},\qquad
D(f)=1-\frac{4z^2}{(1+z)^2}.                                  \tag{2}
```
The first upper bound in (1) holds for the whole price because
the normalized minimum $S/\sqrt{u_1}$ is nondecreasing. Indeed
all normalized thresholds $(i-c)/(1-c)$ are nondecreasing.
We therefore omit that upper bound when testing summands. All pure radicals
with $`1\le d<7`$ satisfy (1). For $2\le d\le7$ it suffices to show
```math
0\le z\lt z_*=\frac{2\sqrt5-1}{9}=.38579288\ldots ,
\qquad z\gt 0\text{ if }d=7 .
```
Indeed the two strict lower bounds are immediate, the curvature
upper bound follows from $u_1/x\le1/2$ and $`(1+3z)/(1-z)<4`$,
and $`2-4z_*^2/(1+z_*)^2=\gamma`$.

## 2. The first 66 targets and the sharp example

Use the [short tables](../all-targets.md#3-the-first-66-targets).
Constant normalized prices become multiples of $\sqrt{u_1}$.
The asymmetric prices at $8,11,17,31$ are positive multiples of
square roots of decreasing affine functions with zeros between
one and two. The common offer with two $\sqrt{u_2}$ uses only
pure radicals. The first option at 38 is $(24-6c)/\sqrt{u_6}$,
so $z=2/u_6$ on its winning interval $`c<1/5`$.
The special prices at 37 and 58 are covered in Section 3.

For $m$ mains and $\ell$ reciprocals in normalized label $d$,
the original price has $N=m+\ell$ and $W=(d-1)\ell$.
In label 2 all active pieces have $`c<1/2`$ and $\ell\le m$ except
$(m,\ell)=(2,3)$ at 8, where $`c<1/5`$. Thus $z\le1/3$.
In label 3 we have $`c<1/3`$ and $\ell\le m$ except $(4,5)$ at 38,
giving $z\le3/8$ outside this exception. These restrictions also
follow directly from the [table from one fifth](../nearcritical/finite-window.md).

At 38 the [row-9 switch](../plusone/ninth-row.md) gives the second
option $4q+5/q$ in normalized units, $`q=\sqrt{u_3/u_1}`$. It takes
over at a shift below $.009$ and wins until it reaches 10.
Solving at the upper end gives
```math
q^2=\frac{15+5\sqrt5}{8},\qquad \tau=\frac{47-20\sqrt5}{19}.
```
On this piece $z=10/(9u_3)$ increases to $`z_*`$. Thus
$D(S)\downarrow\gamma-1$ as $c\uparrow\tau$. Every
$`\alpha>\gamma`$ gives positive second derivative on a nonempty
interval just before $\tau$.

## 3. The other prices

For $`M>66`$ we can restrict to $c\le1/5$ since beyond that the
[all-equal price](../nearcritical/finite-window.md) wins.
Use the [lookup](../all-targets.md#1-the-formula-for-m66).

**Integer prices.** With label sum $p$ and longest length $N$,
$`W=dN-p>0`$. An all-main partition can be lengthened by replacing
one main by $d$ labels 1, preserving the score. We show
$z\le.385$ for every winning integer price.

Write $M=C(k)+j$ where $C(k)=k(k-1)/2$ and $1\le j\le k$.
For $k\ge250$ use the [longest-partition bound](one-table.md#2-two-index-choices-really-suffice).
With $q$ the first baseline index and $U=p-d\lfloor(p-N)/(d-1)\rfloor$,
```math
W\le(d-1)U,\qquad U(U-d)\le p(p-d)-2dM+6d\lt 2q+6d .
```
Here $p\le q$ and $`(q-1)(q-1-d)<2dM`$ by definition.
Also $`p>\sqrt d(k-1)`$ by the score bound $2dM\le p^2$, and
$`q< P=\sqrt d(k+1)+d+1`$. Thus
```math
\frac W{\sqrt d}\le
\frac{d-1}{\sqrt d}\left(d+\sqrt{2P+6d}\right)\lt .41(k-1).
```
For the last inequality take $d=7$ and $k=250$, since the ratio
to $k-1$ decreases in $k$ and increases in $d$. Consequently
$`z=dW/(u_d(p+W))<(10/9)(.41/1.41)<.33`$.
For $`12\le k<250`$ the short check in Section 4 excludes all
1,240 offers with $`W/(N(d-1/5))>.385`$.

**Stable and mixed sums.** The stable branches are sums of pure
radicals and possibly $`3\sqrt{u_5}-2/\sqrt{u_5}`$ or
$`3\sqrt{u_2}+1/\sqrt{u_2}`$. The last has $`-.19<z<0`$ and
$1.8\le x\le2$, so (2) still gives the required bounds.
For $A,E$ group any $(2-c)/\sqrt{u_5}$ with $m$ copies of
$\sqrt{u_5}$. This gives $z=3/((m+1)u_5)$ with $m\ge3$.
Indeed in $E$ the label sum of the tail is at most 14 and the
chosen index is at least 26, since $`H_5(26)+3<67`$.

**Reciprocal tails.** This covers $B,D$, label 4 and the early
prices at 37 and 58. Besides pure radicals the entries in original
units are $`h=u_{d-1}/\sqrt{u_d}`$ and $l=u_1/h$, for $3\le d\le6$.
There are at least three highs per two lows. Thus use nonnegative
combinations of $h$ and $3h+2l$. For $h$, $z=1/u_d\le1/2.8$.
For $3h+2l$ use the polynomial test below. It also handles the
exceptional list at 213 directly.

**Tail $G$.** By [the coverage from one twentieth](../nearcritical/thirteen.md)
this price is needed only up to $c=1/20$. Write
```math
S=n\sqrt{u_3}+g,\qquad g=\frac{14-16c+4c^2}{\sqrt{u_1u_2u_3}} .
```
Its index is $3n+9$ and the target is $3C(n+3)+2$, so $n\ge5$.
The twenty
cases $`5\le n<25`$ all lose by Section 4. For $n\ge25$ write
$`K=u_1u_2u_3>5.46`$. Differentiation gives
```math
\begin{aligned}
 2K^{3/2}g'&=-38+104c-90c^2+32c^3-4c^4,\\
 4K^{5/2}g''&=-6+352c-696c^2+560c^3-230c^4+48c^5-4c^6 .
\end{aligned}
```
Hence $`5<g<6.1`$, $`-1.5<g'<0`$ and $`|g''|<.05`$.
It follows that
```math
1.71n+5\lt S\lt 1.74n+6.1,\quad
.28n\lt -S'\lt .292n+1.5,\quad
.048n-.05\lt -S''\lt .05n+.05 .
```
These imply (1), using
$`(1.71n+5)(.048n-.05)>.69(.292n+1.5)^2`$ for $n\ge25$.

## 4. Integer verification

Run the following with Python 3.10 or later from the directory containing
[the comparison library](count_below.py), with assertions enabled.
For $f=P/\sqrt K$, the polynomials $H,J$ in the code are
$2K^{3/2}f'$ and $4K^{5/2}f''$. The first two inequalities checked
give the lower and upper curvature bounds, the third gives the
slope lower bound and the fourth gives $`D(f)>.69>\gamma-1`$.
Strict positivity follows from positive coefficients after the
substitution $c=t/(5(1+t))$ and clearing the denominator.

The last loop uses the [strict comparison test](count-below.md#5-verification-with-integers)
on closed intervals. Each rejected offer loses to a single competitor
throughout each interval checked. Adjusting 93 implements the last
correction to the lookup.

~~~python
from count_below import C, S, offers, less, add, mul, sq, u, shift

def derivative(P):
    return tuple(i*x for i,x in enumerate(P) if i)

def check(P,K):
    H=add(mul(2,derivative(P),K),mul(-1,P,derivative(K)))
    J=add(mul(2,derivative(H),K),mul(-3,H,derivative(K)))
    for A in (add(mul(-1,sq(u[7]),J),mul(-1,P,sq(K))),
              add(mul(sq(u[1]),J),mul(P,sq(K))),
              add(mul(-1,u[7],H),mul(-1,P,K)),
              add(mul(-100,P,J),mul(-69,sq(H)))):
        assert min(shift(A,0,S//5))>0

for d in range(3,7):
    x,y=u[d],u[d-1]
    check(add(mul(3,sq(y)),mul(2,u[1],x)),mul(x,sq(y)))
check((224,-108,12),mul(u[3],u[5],u[7]))

G=I=0
for M in range(67,C(250)+1):
    tests=tuple((2,21,'I',13) if M==93 and x[0]==2 else x
                for x in offers(M))
    for x in tests:
        d,p,w,n=x
        if w=='G' and p<84:
            G+=1
            ranges=((0,S//20),)
        elif w=='I' and 1000*(d*n-p)>77*n*(5*d-1):
            I+=1
            ranges=((0,S//20),(S//20,S//5))
        else:
            continue
        for a,b in ranges:
            assert any(less(y,x,a,b) for y in tests if y!=x)
assert (G,I)==(20,1240)
~~~

## 5. Sharp bounds and the distribution of failures

As $M$ grows, every winning integer test has $W=O(\sqrt k)$
and $p\asymp k$ by Section 3. Thus $z=O(k^{-1/2})$ uniformly
on its winning pieces. Every other nonconstant normalized test
has order $k$ copies of a pure radical and a bounded tail whose
first two derivatives are uniformly bounded on $0\le c\le1/5$.
Indeed each tail has fixed size and each pair scores at most
a constant there, while the required score has order $k^2$.
It follows that $D(S)\to1$ uniformly over all smooth pieces as
$M\to\infty$, including the all-equal piece where it is exactly
one. This proves the finite-exception statement for $`\alpha<2`$.
The constants on the right in (1) are attained at $M=1$.
The constants on the left are sharp by (2) along arbitrarily
large targets with a winning integer piece at label 7.

For the square, every winning integer piece with $`d>1`$ gives
```math
S^2=N^2u_d-2NW+W^2/u_d,\qquad (S^2)''=2W^2/u_d^3\gt 0.
```
Already $M=4$ gives $N=3,W=1,d=2$ near zero.
By the [six-curve distribution theorem](../plusone/inverse-switches.md#2-exact-switches-and-their-limiting-distribution),
on a set of targets of natural density one only the pure-ones
price and integer tests occur. Every path there has positive
limiting frequency, including paths starting at 7. The single-label
path through 1 has density
```math
G(0)=\int_0^1\prod_{d\in\{2,3,5,6,7\}}
\left[1-\sqrt d\left(v-\frac{\sqrt d-1}{2}\right)\right]_0^1
\,dv=0.4886939241\ldots ,
```
where brackets clip to $`[0,1]`$. Exactly this path gives an affine
square on that density-one set. All other paths have a strictly
convex piece and hence fail concavity. This gives density $1-G(0)$
for failure. Finally every target has a last piece proportional
to $\sqrt{1-c}$ by the [binary formula](../nearcritical/all-budgets.md).
Its $\alpha$-th power is strictly convex for $`\alpha>2`$.
