# An exact main block at $k\ge 10^4$

Use normalized coordinates and put
```math
C(k)=k(k-1)/2,\quad a_j=(j-c)/(1-c),\quad Q_j=\sqrt{a_j}
\quad(j\ge1),\qquad f(v)=\lfloor(1-c)v+c\rfloor,\quad \ell(v)=v-f(v).
```

**Theorem.** Let $k\ge10^4$ and $`0<ck\le4`$. In any minimum-sum
vector attaining a target $M$ with $`C(k)<M\le C(k+1)`$, one of the
following holds.

* For some $`d\in\{2,3,5,6,7\}`$ the exact copies of $Q_d$ have
  total mass at least $k/10$.
* The total mass outside $`[1,1.09]\cup[Q_4,2.09]`$ is less than 360.

The first conclusion supplies the block in the
[rescaling argument](rescale-upgrade.md) for $`ck<6-2\sqrt2`$.
The second meets the [integer tests](integer-upgrade.md).
The proof allows the actual score to exceed the target, including
at budget $k+1$. For a maximum-score vector of least mass at a
budget in $`[k,k+1)`$ one can take its score as target whenever it
beats $C(k)$.
At equality sampling forces the least-mass list to consist of $k$ ones.

## 1. An interval with 120 entries

Omit zeros. Let $T=k+u$ be the attained sum, $B$ the score and
```math
D=T^2-2B=\sum_i y_i^2+2\sum_{i\lt l}\ell(y_i y_l).
```
By [sampling and the tight-edge weights](../finite-method.md),
$`0<u\le1`$, and a set with no internal tight edge has mass at most
the mass of its possible tight neighbors. We have $`D<3k`$. For any
subset write $D'$ for the same expression restricted to the subset.
Disjoint subsets have nonnegative cross losses.

In a class with $f(y_i^2)=j$, every pair scores $j$. For $N$ members
of total mass $S$ this gives
```math
D'=S^2-jN^2+jN. \tag{1}
```
Some $1\le j\le11$ has at least 120 members with $y_i^2\le j+0.015$.
To prove this, put $R_0=3.4$ and suppose otherwise. The contribution
to $R_0T-D$ is at most $R_0^2/4$ for class zero, and nonpositive for
classes $j\ge12$ by the diagonal. For $1\le j\le11$ set
$`A_j=R_0\sqrt j-j`$ and $z=S-N\sqrt j$. Then
```math
R_0S-D'=A_jN-(2\sqrt j N-R_0)z-z^2.
```
At $N\le120$ this is at most $`120A_j+R_0^2/4`$. At $`N>120`$ we have
$z\ge(N-120)(\sqrt{j+0.015}-\sqrt j)$, so the bound is
$A_jN-0.0149(N-120)^2$. Thus
```math
R_0T-D\le3R_0^2+\sum_{j=1}^{11}
\left(120 A_j+\frac{A_j^2}{4\cdot0.0149}\right)\lt 3600,
```
contrary to $`R_0T-D>0.4k`$. The short checks in Section 6 verify
this and the other finite estimates.

## 2. A lower bound for the cost of omitted entries

Fix such a $j$, write $j=d h_0^2$ with $d$ squarefree, and use the
following constants.

| $j$ | $R$ | $h$ | $C$ |
|---|---:|---:|---:|
| $1,4,9$ | $17/3$ | $0.09$ | $800$ |
| $2,8$ | $6.4$ | $1/14$ | $2010$ |
| $3$ | $6.4$ | $1/14$ | $1080$ |
| $5,6,7,10,11$ | $4.45$ | $0.1$ | $250$ |

Let $G$ consist of the entries in
```math
[Q_{s^2},s+h],\qquad s=m\sqrt d\lt R,\quad m=1,2,\dots .
```
The intervals are disjoint, and all 120 entries found above belong
to $G$. For their labels and all other labels in $G$,
$`(s+h)(s'+h)<ss'+1`$ by the table, using $s,s'\le5$ for $d=1$.
Hence internal scores are at most $ss'$.
Write $s_i$ for the labels, $`A=\sum_G s_i`$, $`U=\sum_G(y_i-s_i)`$,
$W=T-A-U$ and $D_W$ for the expression $D'$ off $G$. For $i\in G$
define
```math
q_i=\sum_{l\notin G} f(y_i y_l),\quad
N_i=\#\{l\notin G:y_i y_l\ge1\},\quad
q_i'=
\begin{cases}
  \lfloor y_i W\rfloor & d=1,\\
  \lfloor(1-c)y_i W+cN_i\rfloor & d\gt 1 ,
\end{cases}
\qquad r_i=q_i'-q_i\ge0.
```
In both cases $`q_i'\le y_i W`$. We claim that
```math
D_W+2\sum_G r_i\ge RW-C-110. \tag{2}
```

Classify the omitted entries by $l=f(y^2)$. Class zero costs at
least $R$ times its mass minus $R^2/4$, and for $l\ge R^2$ the
diagonal suffices. For $`1\le l<R^2`$ with $jl$ nonsquare call an
entry early if
```math
y^2\lt \frac{(\lfloor\sqrt{jl}\rfloor+1)^2}{j+0.015}.
```
Against any of the 120 entries $t$ we have
$f(ty)\le b=\lfloor\sqrt{jl}\rfloor$. Its contribution before
the last rounding in $r_i$ is at least
```math
(1-c)ty+c-b\ge F_{jl}+(1-c)\sqrt j\,(y-\sqrt l),\qquad
F_{jl}=(1-0.0004)\sqrt{jl}+0.0004-b .
```
Section 6 checks $R\sqrt l-l\le110F_{jl}$.
As $`R<110(1-c)\sqrt j`$, the quantity $Ry-y^2$ is at most
110 times that contribution.
All the other contributions are nonnegative. As $r_i\ge0$ and
the rounding costs less than one, $`2\sum_G r_i`$ covers the sum of
$Ry-y^2$ on all early entries up to a loss of 110. Indeed one can
average over the 120 rows and multiply by 110.

All remaining entries in class $l$ satisfy $y^2\ge l+g_l$ with
```math
g_l=\begin{cases}
\min(1,2h\sqrt l+h^2)& jl\text{ square},\\
\min(1,(b+1)^2/(j+0.015)-l)& jl\text{ nonsquare}.
\end{cases}
```
In the square case $\sqrt l$ is one of our labels, and $y$ lies
above its interval. In the nonsquare case $`g_l>0`$ since $`0.015l<1`$.
By (1), for any number $N$ of these remaining entries,
```math
RS-D'\le \frac{(R\sqrt{l+g_l}-l)^2}{4g_l}. \tag{3}
```
Indeed for $x=\sqrt{l+g_l}$ we maximize over $S\ge Nx$.
If $Nx\ge R/2$ the maximum is at $Nx$, giving (3) by completing
the square in $N$. If $`1\le N<R/(2x)`$ the maximum is
$R^2/4+lN(N-1)$, increasing up to $N=R/(2x)$, where the same
estimate applies. The sum of (3) plus $R^2/4$ is below $C$ by
Section 6, proving (2).

For subsequent use, the internal bound in $G$ gives
```math
D\ \ge\ \sum_G s_i^2+2AU+U^2+
      2\sum_G(y_iW-q_i')+D_W+2\sum_G r_i . \tag{4}
```
In particular $2AU\le D$. We may also use the actual diagonal
$`\sum_G y_i^2`$ in place of the first three terms of (4) by dropping
all internal losses there.

## 3. Comparing with a cheaper row

Set $`m_i=s_i/\sqrt d`$. For $`d>1`$ suppose there is no block as in
the theorem. Write $H$ for the actual mass in $G$ with $m_i\ge2$.
Within the first interval a member strictly above $Q_d$ cannot
have a tight neighbor there. The tight-edge weights therefore give
```math
W+H\gt 0.45k \qquad (d=2,3,5,6,7). \tag{5}
```
From (2), (4) and the actual diagonal,
```math
D\ge\sqrt d\,(T-W+H)+RW-C-110. \tag{6}
```
For $d=10,11$ this already exceeds $3k$. For $d=5,6,7$ the right
side is at least $`(0.55\sqrt5+0.45\cdot4.45)k-360>3k`$ by (5).
For $d=2,3$ we obtain respectively
```math
W\lt 0.326k,\qquad W\lt 0.207k
```
by substituting $`H>0.45k-W`$ in (6). In both cases
$`A\ge(T-W)/(1+h/\sqrt d)>0.64k`$, so $`U<3`$. The sum $H_s$ of
the labels counted by $H$ is then above $0.123k$ for $d=2$ and
above $0.242k$ for $d=3$.

We give a common rounding argument for $d=1,2,3$.
For $d=1$ use $H_s$ for the sum of labels $s_i\ge3$.
Put
```math
\tau=Q_d/\sqrt d,\quad b=T(1-1/\tau),\quad X=dT/Q_d,\quad
p=\lceil X\rceil-1,\quad \theta=X-p,\quad
J=\min(3,\sqrt d+2b+2\theta/\sqrt d).
```
The row with $\lfloor p/d\rfloor$ copies of $Q_d$ and $p\bmod d$
copies of $1/Q_d$ costs at most $`pQ_d/d<T`$ and scores at least
$p(p-d)/(2d)$. Thus $`D<T^2-p^2/d+p\le(\sqrt d+2b+2\theta/\sqrt d)T`$,
using $`X=\sqrt d\,(T-b)`$. Together with $`D<3k`$ this gives $`D<JT`$.

Say that row $i$ passes the comparison when
```math
q_i'\lt m_i X-s_i A. \tag{7}
```
The product $s_i A$ is integral, so
$`q_i'\le m_i p+\lceil m_i\theta\rceil-1-s_i A`$ on such a row.
Since $`\lceil m_i\theta\rceil-1\le m_i-1`$, it follows that
```math
s_i^2+2s_i U+2(y_iW-q_i')\ge
J s_i+(m_i-1)(m_i d-2).
```
On the other rows the same inequality holds with an additional
subtraction of $`2+2s_i(b-U)_+`$ on the right. Indeed
$`y_i W\ge q_i'`$ and
$`J s_i+(m_i-1)(m_i d-2)\le s_i^2+2s_i b+2`$.
The extra term $`(m_i-1)(m_i d-2)`$ is nonnegative and at least
$\kappa s_i$ on the labels counted by $H_s$, where
$\kappa=2/3$ for $d=1$ and $\kappa=0.70$ for $d=2,3$.
Writing $F$ for the sum of labels on the failing rows and using
$JU-U^2\le9/4$, (4) gives
```math
D_W+2\sum_G r_i+\kappa H_s
\le 3W+9/4+2F\big(1/\sqrt d+(b-U)_+\big). \tag{8}
```

## 4. The low entries that can affect rounding in rows 2 and 3

Suppose $d=2$ or 3. We prove $F\le\tau W$. In the upper bound on
$q_i'$ we keep the shift on each positive edge. This makes the
correction depend primarily on omitted entries below $\sqrt d$.

Write $`y_i=Q_{s_i^2}+z_i`$ on $G$, $`Z=\sum_G z_i`$ and
$`P=\sum_G(Q_{s_i^2}-\tau s_i)`$. Subtraction of squares gives
```math
P\ge \frac{3c}{8d}H_s .
```
Indeed for $m\ge2$ the difference between $Q_{m^2d}/(m\sqrt d)$
and $\tau$ is $c(1-1/m^2)/(d(1-c))$ divided by the sum of the
two ratios, which is at most $2/\sqrt{1-c}$. Also
```math
\frac1\tau-\frac{(1-c)Q_{s^2}}s
=\sqrt{1-c}\left(\frac1{\sqrt{1-c/d}}-\sqrt{1-c/s^2}\right)
\ge (1-c)c\left(\frac1{2d}+\frac1{2s^2}\right).
```
Let $w_0$ be the omitted mass below one. Define
```math
L=\left(1+\frac h{\sqrt d}-\frac1{2d}\right)w_0
+\sum_{\substack{y\notin G\\1\le y\lt \sqrt d}}
    (1/\sqrt d-y/d)+cT/d .
```
Here and below $y\notin G$ means an omitted entry, with multiplicity.
The last inequality and the definition of $q_i'$ give
```math
q_i'\le s_i W/\tau +c s_i L+z_i W . \tag{9}
```
To check this, put $s=s_i$ and bound
$`\mathbf1_{\{y_i y\ge1\}}/s-(1/(2d)+1/(2s^2))y`$ for each omitted $y$.
Below one use $`\mathbf1_{\{y_i y\ge1\}}/s\le(1+h/\sqrt d)y`$.
For $1\le y\le\sqrt d$ the maximum of
$1/s-(1/(2d)+1/(2s^2))y$ over $s\ge\sqrt d$ is at $\sqrt d$.
For larger $y$ this expression is nonpositive by AM-GM.
The factor $1-c$ in the lower bound costs at most $cT/d$ in $L$.

We have $`L<0.022k`$. For a proof, group the terms $`1\le y<\sqrt d`$
by the **ordinary** integer $l=\lfloor y^2\rfloor$. For $`1\le l<d`$
set $t_l=1/\sqrt d-\sqrt l/d$. The same early test as in
Section 2 applies, since $jl$ is nonsquare. Each early entry incurs
loss at least $`\{\sqrt{jl}\}`$ against each of the 120 selected entries.
The $n_l$ others in that class have squares at least $l+g_l$ and
every mutual score is at most $l$, contributing at least $`g_l n_l^2`$
to $D$. These internal costs and $w_0^2$ have sum at most $D$.
Cauchy–Schwarz and $`D<3k`$ therefore give
```math
\frac Lk\le \sqrt{\frac3k
  \left(\left(1+\frac h{\sqrt d}-\frac1{2d}\right)^2+
    \sum_{l=1}^{d-1} t_l^2/g_l\right)}
+3\max_{1\le l\lt d}\frac{t_l}{240\{\sqrt{jl}\}}+\frac{cT}{dk}
\lt 0.022 .
```
Section 6 checks the last inequality for $j=2,3,8$.

The lower bounds on $H_s$ give $`P>\tau c L`$ as $`\tau<1.001`$.
Now $`m_i X-s_i A=s_i(W+Z+P)/\tau`$. By (9), every failing row
satisfies $`\tau z_i W>s_i Z`$, giving $F\le\tau W$ by summation,
also when $Z=0$. Moreover $U\ge(1-1/\tau)(T-W)$, so
$(b-U)_+\le0.501 cW$. Since $`W<0.326k`$,
```math
2F(1/\sqrt d+(b-U)_+)\le2.73W .
```
Combining (8) with (2) gives
$0.67W+0.70H_s\le2010+110+9/4$.
This contradicts $`W+H_s>0.45k-3`$ from (5).

## 5. The integer case

Let $d=1$. If $U=0$, $G$ consists entirely of ones, as $`c>0`$.
The actual diagonal and (2) give
$D\ge T+(R-1)W-910$, so $`W<0.45k`$. Thus there are more than $k/2$
exact ones. The [exact-ones test](integer-upgrade.md)
gives the stable list, whose exceptional mass is less than 10.

Suppose $`U>0`$. Since $`q_i'\le y_i W`$ and $`m_i=s_i`$, failing (7)
requires $`(y_i-s_i)W\ge s_i U`$. Thus $F\le W$. By (8),
```math
D_W+2\sum_G r_i+\tfrac23 H_s\le 5W+9/4. \tag{10}
```
Using (2) at $R=17/3$ gives $`W+H_s\le(3/2)(910+9/4)<1369`$.
Hence $`A\ge(T-W)/1.09>0.79k`$, and $2AU\le D$ gives $`U<2`$.
Some label $q=1$ or 2 has total label mass above $0.43k$.
At least 120 of its entries lie in $`[q,1.001q]`$, since the total
label mass of those above this interval is below $1000U$.

For a sharper estimate choose $t$ among these 120 entries minimizing
$\sum_{y\notin G}\ell(ty)$. Then
$`2\sum_G r_i\ge120(\sum_{y\notin G}\ell(ty)-1)`$.
It suffices to consider omitted entries for which
```math
120\ell(ty)\lt Ry-y^2\le R^2/4\lt 8.03. \tag{11}
```
Indeed we may drop all others in an upper bound on
$`RW-D_W-2\sum_G r_i`$ after paying the constant 120.
For such an entry put $a=f(ty)/q$. This is positive, since otherwise
$\ell(ty)=ty\ge y$. Also
```math
0\lt y\lt R,\qquad a/1.001\le y\le a+\ell(ty)/q,\qquad a\lt 1.001R .
```

* If $a$ is integral then $a\le5$ and $`y<a+0.09`$.
  Thus $`y<Q_{a^2}`$ by omission from $G$. For two such entries
  $`y y'<Q_{a^2}Q_{a'^2}\le a_{aa'}`$, by
  $(aa'-c)^2-(a^2-c)(a'^2-c)=c(a-a')^2$.
  Also $`y y'\ge aa'/1.001^2>aa'-0.065`$. The loss exceeds $0.93$.
* Otherwise $q=2$ and $a$ is a half-integer. For two such entries
  $aa'\le5.5^2$ and $`y y'>aa'-0.065`$. For the upper bound use
  $a\ge y-\ell(ty)/2$ and (11), giving
  $`\displaystyle y y'-aa'\le\frac{y y'(2R-y-y')}{240} \le\frac{8R^3}{27\cdot240}<0.225`$
  by AM-GM. Since $`\{aa'\}`$ is $1/4$ or $3/4$, the loss exceeds $0.18$.

A class with $n$ entries and loss at least $\sigma$ on each pair
contributes at most $8.03n-\sigma n(n-1)$ after the diagonal.
Therefore
```math
RW-D_W-2\sum_G r_i\le
120+\frac{(8.03+0.93)^2}{4\cdot0.93}
   +\frac{(8.03+0.18)^2}{4\cdot0.18}\lt 236 .
```
Together with (10) this gives
$`W+H_s+U<(3/2)(236+9/4)+2<360`$.
This includes all mass outside the two asserted intervals.

## 6. Rational checks

The following Python code bounds each square root between consecutive
multiples of $10^{-8}$. The three tests concern the first interval,
the coefficients and sum in (2), and the low-entry bound in Section 4.

~~~python
from fractions import Fraction as F
from math import isqrt

P = 10**8
def lo(x):
    return F(isqrt(int(P*P*x)), P)

def hi(x):
    return lo(x) + F(1,P)

R0 = F(17,5)
a = [R0*hi(j) - j for j in range(1,12)]
assert 3*R0**2 + sum(120*t + t*t/F('0.0596') for t in a) < 3600

for j in range(1,12):
    if j in (1,4,9):
        R,h,C = F(17,3), F('0.09'), 800
    elif j in (2,3,8):
        R,h,C = F('6.4'), F(1,14), 1080 if j == 3 else 2010
    else:
        R,h,C = F('4.45'), F('0.1'), 250
    cost = R**2/4
    d = {4:1, 8:2, 9:1}.get(j, j)
    p, v = F(0), F(0)
    for l in range(1,41):
        if l >= R**2:
            continue
        b = isqrt(j*l)
        if b*b == j*l:
            g = min(1, 2*h*lo(l)+h*h)
            G = min(1, 2*h*hi(l)+h*h)
        else:
            gap = (1-F('0.0004'))*lo(j*l) + F('0.0004') - b
            assert R*hi(l)-l < 110*gap
            g = G = min(1, (b+1)**2/(j+F('0.015')) - l)
            if d in (2,3) and l < d:
                t = 1/lo(d)-lo(l)/d
                p = max(p, t/(240*(lo(j*l)-b)))
                v += t*t/g
        assert g > 0
        cost += (R*hi(l+G)-l)**2/(4*g)
    assert cost < C
    if d in (2,3):
        v += (1 + h/lo(d) - F(1,2*d))**2
        assert hi(3*v/10000) + 3*p + F('0.00040004')/d < F('0.022')
print("OK")
~~~
