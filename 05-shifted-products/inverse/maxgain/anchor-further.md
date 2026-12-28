# Exact blocks for every minimizer from $k=300$

Let $C(k)=k(k-1)/2$ and $`C(k)<M\le C(k+1)`$. Use normalized
coordinates, $a_i=(i-c)/(1-c)$ and $`Q_i=\sqrt{a_i}`$ for $i\ge1$,
$f(v)=\lfloor(1-c)v+c\rfloor$ and $\ell(v)=v-f(v)$.

**Theorem.** Let $k\ge300$, $`0<c\le0.0064`$. Every minimum-sum
vector scoring at least $M$ satisfies one of the following tests.

* For some label $d$ in the table, the exact copies of $Q_d$
  have mass at least $\theta_d k$. Use any applicable row.
* The mass outside $`[1,1.08]\cup[Q_4,2.08]`$ is below $0.24k$.

| Range | $d=2$ | $d=3$ | $d=5$ | $d=6$ | $d=7$ |
|---|---:|---:|---:|---:|---:|
| $k\ge300$ | .21 | .17 | .16 | .27 | .37 |
| $k\ge400$ | .33 | .22 | .20 | .32 | .43 |

In particular this covers $`0<ck\le1.91`$. Compared with the
[bound at one thousand](anchor-refined.md), we retain cross losses
between more of the initial intervals. In the rounding comparison,
a change in a coordinate within its interval can affect only a
subset of the omitted entries. Charging errors on this subset
reduces the mass required in the principal interval.

Omit zeros. Let $T$ be the attained mass and $B$ the actual score.
We use [sampling and the tight-edge weights](../finite-method.md).
Thus $`k<T\le k+1`$, and a set with no internal tight edge has mass
at most that of its possible tight neighbors. Put
```math
D=T^2-2B=\sum_i y_i^2+2\sum_{i\lt l}\ell(y_i y_l)\lt 3k.
```
No step assumes $B=M$ or maximal score at the attained mass.

## 1. Finding the first interval

Use $c_0=0.0064$, $h=0.08$ and the following table.

| $j$ | $\rho$ | $\chi$ | $R$ | $C$ |
|---:|---:|---:|---:|---:|
| 1 | .028 | 20 | $11/3$ | 52 |
| 2 | .034 | 32 | 3.70 | 80 |
| 3 | .033 | 40 | 4.00 | 110 |
| 4 | .029 | 18 | $11/3$ | 75 |
| 5 | .035 | 60 | 4.50 | 52 |
| 6 | .035 | 64 | 4.60 | 70 |
| 7 | .035 | 72 | 4.60 | 78 |
| 8 | .026 | 24 | 3.70 | 101 |
| 9 | .026 | 66 | $11/3$ | 131 |
| 10 | .040 | 50 | 3.70 | 45 |
| 11 | .040 | 36 | 3.70 | 46 |

Some $j$ has at least $\chi/2$ entries with $f(y^2)=j$ and
$y^2\le j+\rho$, with the requirement **raised to 48 at $j=9$**.
Use the first such $j$ in increasing order.

Here is the finite verification of existence. We explain the
quadratic estimate used twice in the proof. In an interval of
count $N_i$ let the upper bound on a one-entry gain be $g_i$, the
minimum pair loss $m_i\ge0$, and the lower bounds on cross losses
$L_{il}\ge0$. Then the sum of gains minus twice all pair losses
is at most
```math
\sum_i\big((g_i+m_i)N_i-m_iN_i^2\big)
           -2\sum_{i\lt l}L_{il}N_iN_l. \tag{1}
```
Intervals with $m_i=0$ will have count bounds. By affinity we
need only their endpoints. Once these counts are fixed, subtract
twice their weighted cross losses from the linear coefficients of
the remaining variables. If $`L_{il}\ge\sqrt{m_i m_l}`$ between two
of these, then at fixed $`\sqrt{m_i}N_i+\sqrt{m_l}N_l`$ the quadratic
is convex. Maximizing over nonnegative real counts, an endpoint
removes one variable without decreasing the bound. On each remaining
possible support drop the cross terms and use $`(b_i)_+^2/(4m_i)`$
for a variable with adjusted linear coefficient $b_i$.
The routine **maximize** in Section 6 checks subsets with
$`L_{il}<\sqrt{m_i m_l}`$ on every pair. Its recursion chooses a
largest index and intersects with its smaller neighbors. The
sum of all their costs is an upper bound for pruning.

Suppose the claim fails and take $R_0=3.46$. Bound $R_0T-D$ using
gain $R_0 y-y^2$. Class zero contributes at most $R_0^2/4$ since
its internal contribution to $D$ is the square of its mass.
Classes $j\ge12$ have nonpositive gains. In each remaining class
split $y^2-j$ at
```math
0,\ \rho,\ .07,\ .125,\ .2,\ .34,\ .63,\ 1+jc_0/(1-c_0).
```
For a part $`[a,b]`$ the squared values are in $`[j+a,j+b]`$,
giving internal loss at least $a$ since every pair in the class
scores $j$. For two parts of the same class the cross loss is at
least the geometric mean of the two lower deviations, by
$\sqrt{(j+a)(j+a')}\ge j+\sqrt{aa'}$. For other classes use
$(xx'-\lfloor zz'\rfloor)_+$ for value intervals $`[x,z]`$ and
$`[x',z']`$. The first part of each class has count at most the
requirement minus one, giving the bounded variables in (1).
If two endpoint counts are positive and their interaction cancels
the entire gain of either, we may set that count to zero.
The **initial** check gives $`R_0 T-D<138`$, impossible at $k\ge300$.

## 2. The omitted coordinates that can change a score

Write $j=d q^2$ with $d$ squarefree. Use all entries in the
disjoint intervals
```math
[Q_{s^2},s+h],\qquad s=m\sqrt d,\quad 1\le m\le m_*,
\qquad
m_*=\begin{cases}
5&d=1,\\ 3&d=2,\\ 2&d=3,5,\\ 1&d=6,7,10,11
\end{cases}
```
as $G$, with labels $s_i$. These include the selected entries.
All internal scores are at most $`s_i s_l`$ since the largest label
is at most 5. Write
```math
A=\sum_G s_i,\quad U=\sum_G(y_i-s_i),\quad W=T-A-U,
\quad D_W=\sum_{i\notin G}y_i^2+
      2\sum_{i\lt l,\ i,l\notin G}\ell(y_i y_l).
```

For $d\ge5$ simply take $`e_i(y)=\ell(y_i y)`$ for $i\in G$ and
omitted $y$. For $d\le3$ put $b=0$ at $d=1$ and $b=c_0$ otherwise.
For label $s$ mark the omitted entries in
```math
\mathcal Y_s=\{y:\ (1-b)s y\lt l\le(s+h)y\text{ for some integer }l\ge1\},
\qquad W_s=\sum_{\mathcal Y_s}y .
```
The strict lower inequality is important. For $s=s_i$ put $`z_i=y_i-s_i`$
when $d=1$, and $`z_i=y_i-Q_{s^2}`$ when $d=2,3$. Define
```math
e_i(y)=
\begin{cases}
s y+z_i y\mathbf1_{\mathcal Y_s}(y)-f(y_i y)&d=1,\\
(1-c)(Q_{s^2}+z_i\mathbf1_{\mathcal Y_s}(y))y+
c\mathbf1_{\{y_i y\ge1\}}-f(y_i y)&d=2,3.
\end{cases}
```
These quantities lie between zero and $\ell(y_i y)$. For unmarked
entries a positive score is at most $(1-b)s y$. For marked entries
the expression before subtracting the score is at most $y_i y$ and
at least the score.

Define $r_i$ as the sum of $e_i(y)$ on the omitted entries for
$d\ge5$, and as the **floor of the sum** for $d\le3$. The finite
estimate proved in Section 5 is
```math
D_W+2\sum_G r_i\ge RW-C+
\begin{cases}
 2\tau_0\max_s W_s/s & d\le3,\\
 0 & d\ge5 ,
\end{cases} \tag{2}
```
where $\tau_0=1$ at $d=1$ and $\tau_0=1.004$ at $d=2,3$.
For $d=1$ the same estimate holds with $C=44.5$ in either of two
additional cases. The first is 10 entries in $`[1,1/(1-c)]`$,
the second is 8 entries in $`[Q_4,a_2]`$. These use $j=1,\chi=20$
and $j=4,\chi=16$ respectively, keeping the same $G$.

For $`d>1`$ write $H$ for the mass with $`m_i=s_i/\sqrt d\ge2`$
in $G$, and $H_s$ for its label sum. The diagonal and (2) give
```math
D\ge\sqrt d\,(T-W+H)+RW-C. \tag{3}
```
The cases $d=10,11$ are impossible. The members of the first
interval above $Q_d$ have no tight edge to that interval, so the
exact copies have mass at least $T-2(W+H)$. For $d=5,6,7$ the
theorem follows by substitution in
```math
W+H\lt \frac{(3-\sqrt d)k+C}{\min(R,2\sqrt d)-\sqrt d}.
```

We record a preliminary bound for $d\le3$. Using the internal
score bound with (2) gives
```math
D\ge \sqrt d\,A+2AU+U^2+RW-C .
```
At fixed $W$ the right side increases with $U$ up to its actual
value, since $`A=T-W-U>\sqrt d/2`$ there. Substituting $U=1.3$
at $d=1$ or $U=1$ at $d=2,3$ would give $`D>3k`$, by the table.
Thus $`U<1.3`$ or $`U<1`$, respectively.

If $j=8$, the earlier interval $j=2$ failed. At most 15 members
of the first interval have square at most $2.034$. The others
contribute at least $1-\sqrt{2/2.034}$ times their mass to $U$.
Consequently
```math
T-W-H\lt 15\sqrt{2.034}+\frac1{1-\sqrt{2/2.034}}\lt 141. \tag{4}
```

## 3. The rounding comparison

For $d\le3$ put $`q_i'=\sum_{y\notin G}f(y_i y)+r_i`$, an integer.
Write $`m_i=s_i/\sqrt d`$, and for $d=1$ use $H_s$ for the sum
of labels at least 3. Define
```math
\tau=Q_d/\sqrt d,\quad X=dT/Q_d,\quad p=\lceil X\rceil-1,
\quad \theta=X-p,\quad b_0=T(1-1/\tau),\quad
J=\min(3,\sqrt d+2b_0+2\theta/\sqrt d).
```
We have $`D<JT`$. Indeed $\lfloor p/d\rfloor$ copies of $Q_d$ and
$p\bmod d$ copies of $1/Q_d$ cost at most $`pQ_d/d<T`$ and score
at least $p(p-d)/(2d)$. Use $X=\sqrt d(T-b_0)$ in
$`D<T^2-p^2/d+p`$. In particular the comparison uses the left
limit even at an exact integer index.

Let $`Z=\sum_G z_i`$. Define $P=0$ at $d=1$ and
$`P=\sum_G(Q_{s_i^2}-\tau s_i)`$ at $d=2,3$.
For $d=2,3$ write
```math
N_i=\#\{y\notin G:y_i y\ge1\},\quad
b_s=(1-c_0)\left(\frac1{2d}+\frac1{2s^2}\right),\qquad
L_i=N_i/s_i-b_{s_i}W .
```
We first treat $d=1$ with $`U>0`$, and $d=2,3$ subject to
```math
P\gt \tau c L_i\quad(i\in G). \tag{5}
```
The definition of $e_i$ gives, at $d=2,3$,
```math
q_i'\le s_i W/\tau+c s_i L_i+z_i W_{s_i}.
```
Indeed $`1/\tau-(1-c)Q_{s^2}/s\ge c b_s`$ by expanding the two
ratios, or using $1/\sqrt{1-x}\ge1+x/2$ and
$\sqrt{1-x}\le1-x/2$. At $d=1$ use
$`q_i'\le s_i W+z_i W_{s_i}`$, with $Z=U$ and $P=0$.

Say a row fails if $`q_i'\ge m_i X-s_i A=s_i(W+P+Z)/\tau`$.
Every failing row then has $`s_iZ\le\tau z_i W_{s_i}`$, strictly for
$d=2,3$. Thus their count is at most $`\tau_0\max_s W_s/s`$,
including when $Z=0$ since that case has no failures.
On every row we have
$`q_i'\le m_i X-s_i A+(y_i-s_i)W`$. On a passing row integrality
gives $`q_i'\le m_i p+m_i-1-s_iA`$. As in the
[earlier rounding estimate](anchor-refined.md#3-the-large-rows-and-the-comparison-at-a-cheaper-price),
these bounds give
```math
s_i^2+2s_i U+2(y_i W-q_i')
\ge J s_i+(m_i-1)(m_i d-2)-2\mathbf1_{\{i\text{ fails}\}}.
```
Indeed the first upper bound on $q_i'$ gives a lower bound
$`s_i^2+2s_i b_0`$, and the second recovers the two points by
direct substitution. The extra term $`(m_i-1)(m_i d-2)`$ is
nonnegative, and at least $(R-3)s_i$ on the labels counted by $H_s$.

Summing the left sides and adding $`D_W+2\sum r_i+U^2`$ gives a
lower bound for $D$ by the internal scores on $G$. Now (2) pays
for the failing rows. Since $`D<JT`$ and $JU-U^2\le9/4$, we get
```math
(R-3)(W+H_s)\lt  C+9/4 . \tag{6}
```
For $j=8$ this contradicts $`W+H>T-141`$ from (4), since $`U<1`$.
For $j=2,3$ we get $`W+H<118.5,113.25`$ respectively.
These bounds suffice at $k=300$ and improve with $k$.

### When (5) fails

Let $s=m\sqrt d$ be the label of a failing comparison in (5).
For labels $s'=m'\sqrt d$ with $m'\ge2$, subtracting squares
gives
```math
\frac{Q_{s'^2}}{s'}-\tau\ge\frac{3c}{8d}
```
since the sum of the ratios is at most $2/\sqrt{1-c}$. Thus
$P\ge3c H_s/(8d)$. As $H\le(1+h/(2\sqrt d))H_s$ and
$`\tau<1.004`$, failure of (5) implies
```math
H\le1.04(8d/3)(N_i/s-b_s W).
```

Use the following values.

| $j$ | $`B_*`$ | $`C_*`$ |
|---:|---:|---:|
| 2 | 6 | 160 |
| 3 | 4 | 115 |
| 8 | 4 | 150 |

Set $`K=1.04(8d/3)(B_*-\sqrt d)`$ and
```math
V(y)=(B_*+\sqrt d-K b_s)y+(K/s)\mathbf1_{\{y\ge1/(s+h)\}}.
```
The second finite estimate in Section 5 gives
```math
\sum_{y\notin G}V(y)-D_W-2\sum_{i'\in G,\,l\notin G}\ell(y_{i'}y_l)
\lt C_* . \tag{7}
```
By the bound on $H$, the sum of $V$ is at least
$`(B_*+\sqrt d)W+(B_*-\sqrt d)H`$. Combining with the actual diagonal
on $G$ yields
```math
(W+H)\lt \frac{(3-\sqrt d)k+C_*}{B_*}.
```
For $j=8$ this contradicts (4). For $j=2,3$ this and the bounds
after (6) prove the claimed table by using $T-2(W+H)$.

## 4. The integer case

If $U=0$ all members of $G$ are exact ones and $j=1$.
Write $u=T-k$ and $E=\sum_{y\notin G}\ell(y)$. For $`W>0`$
we have $E\ge u$ since $E\equiv u\bmod1$ and every omitted entry
has positive loss against one. The check for (2) in Section 5
directly gives $D_W+20(E-1)\ge RW-52$ with $t=1$. With $n\ge10$
ones we have
```math
(1+2u)T\gt D\ge n+2nE+D_W\ge(1+2u)n+RW-52 .
```
This gives $`W<78`$. In particular $`n>k/2`$. Put $a=\sum f(y_i)$.
Sampling off the ones gives
$`C(k)<B\le C(k)+k-n(k+1-a)`$, so $a\ge k$.
If $a=k+1$, all entries are ones. Otherwise the error $T-a$
is at most one, and [the closed endpoint argument](all-integer.md#1-left-limits-and-the-endpoint-of-the-tail-bound)
gives $M-C(k)\le2$. Both stable jumps cost less than one at
$c\le0.0064$. The [equality cases](../tailopt/exact-targets.md)
for the tail with $a=k$ leave only the stable tails, of total
mass below 9. This proves the claimed bound also for
$`300\le k<325`$, where $`W<78`$ alone would not suffice.
At $W=0$ there is nothing to prove.

Now suppose $`U>0`$. By (6) we have
$`W+H_s<\tfrac32(C+9/4)`$. When $j=9$ at least 48 labels are
threes, so $H_s\ge144$. A member of $G$ above $s_i/(1-c)$
cannot have a tight neighbor in $G$. For label two the same holds
already above $a_2$. Indeed for each label $l\ge1$ one has
$`a_{2l}/Q_{l^2}\le a_2`$, since the numerator of $`a_2^2 Q_{l^2}^2-a_{2l}^2`$
over $(1-c)^3$ is $c(l-1)(4+c(l-3))$, and
internal products stay below the next threshold. Thus all members
of the first two intervals outside $`[1,1/(1-c)]`$ and $`[Q_4,a_2]`$
have combined mass at most $W$ by the tight-edge weights.
The two smaller intervals together have mass at least
```math
T-2W-H_s-U\gt
k-3(C+9/4)+H_s-1.3\gt 42,
```
using $C\le75$ for $j=1,4$ and the bound on $H_s$ at $j=9$.
Therefore there are 10 entries in the first or 8 in the second.
We can reapply (6) with $C=44.5$ to obtain
```math
W+H_s+U\lt \tfrac32(44.5+9/4)+1.3\lt 72.
```
This covers all the mass outside the two intervals in the theorem.

## 5. Verifying the two estimates for omitted entries

We give the details behind the routine **check**.
For (2), choose an entry $t$ among the $\chi/2$ selected entries minimizing
$`\sum_{y\notin G}e_t(y)`$ among them. Subscripts on $e$ here denote
the corresponding row. At $j=9$ choose from any 33 of the 48
entries. For the two additional tests in Section 2 select from
the stated smaller intervals. For (7) minimize the sum of the
ordinary losses $\ell(ty)$ instead. Write $E_t(y)$ for the
function being summed in the chosen test.

We need an upper bound on the sum of
```math
V(y)-y^2-\chi E_t(y) \tag{8}
```
over omitted entries, minus twice all their mutual losses.
For (7) use its $V$ and upper bound $`C_*`$. For (2) use
$`V(y)=Ry+(2\tau_0/s)y\mathbf1_{\mathcal Y_s}(y)`$ at each label
$s$ if $d\le3$, and simply $Ry$ otherwise. Use upper bound
$C-\chi$ if $d\le3$, and $C$ otherwise. These tests suffice
by the choice of $t$ and because each of the $\chi/2$ floors
in (2) costs at most one. For $t=1$ this also gives the direct
inequality used in Section 4, since $e_t(y)=\ell(y)$ there.

We keep only positive summands of (8). For $p=f(ty)\ge1$,
```math
E_t(y)\ge \max(0,q_0 y+b-p),\qquad q_0=(1-b)\sqrt j ,
```
with $b=c_0$ for (2) at $d=2,3$ and zero otherwise.
Indeed $`E_t(y)\ge(1-c)\sqrt j\,y+c-p`$ in that shifted case, and
if $`\sqrt j\,y<1`$ the right side with $c_0$ is nonpositive.
When $p=0$ we have $`E_t(y)\ge q_0 y`$. Such entries contribute
nothing positive since $\chi q_0$ exceeds every coefficient
of $y$ in (2). In (7) the indicator contributes at most
$(K/s)(s+h)y$, which the code includes in the same test.

Separate the possible terms $V(y)\le a y+k_0$ on their indicated
ranges. For marked entries with integer $l$ the range is
$`[l/(s+h),l/((1-b)s))`$. For the indicator in (7) use its
lower endpoint $1/(s+h)$. An unrestricted term with the
indicator absent is also included. An entry is assigned to one
applicable term. The code checks $`10a+k_0<100`$ and $`a<\chi q_0`$,
so we need only $`y<10`$. Let $X$ bound $t$ from above, usually
$\sqrt{j+\rho}$. Then $p\le10X$ and $y\ge p/X$. In the additional
tests $X=\sqrt j/(1-c_0)$, and use $y\ge p-c_0$ at $j=1$.
At $j=4$ use $`y\ge\min(p/2,(p-c_0)/(2-c_0))`$ since $t\le a_2$.
For $F=\chi q_0-a$ and $g=\chi(p-b)+k_0$ we have
```math
y\lt \frac{2g}{F+\sqrt{F^2+4g}}.
```
This follows by dropping the zero in the maximum in the estimate
for $E_t$. For the extra restriction $`y<a`$ in (2) use positivity
of (8).

Intersect these bounds and split off each retained interval
$`[Q_{l^2d},l\sqrt d+h]`$ of $G$. A piece cut off on the lower
side keeps the tag $l$, certifying $`y<Q_{l^2d}`$ even when its
upper bound is rounded up using $c_0$. This is valid because
the actual entry is omitted and $`l\sqrt d/\sqrt{1-c_0}<l\sqrt d+h`$.
Untagged pieces use ordinary product
bounds. On $`[x,z]`$ an upper bound on (8) is the value of
```math
Y(a-Y)+k_0-\chi\max(0,q_0 Y+b-p)
```
at $Y=\min(z,\max(x,\min(a/2,(p-b)/q_0)))$.
The quadratic decreases after the breakpoint.

For two pieces, use the score bound $\lfloor zz'\rfloor$ unless
both carry tags $l,l'$. In the latter case use $dll'-1$, since
$`Q_{l^2 d}Q_{l'^2 d}\le a_{dll'}`$ by subtraction of squares.
Subtract the score bound from $xx'$ and take the positive part
to bound the loss from below. The diagonal case yields a strictly
positive within-piece loss bound, checked in the code. Applying
(1) completes both tests. All endpoints used in these estimates
are rounded outwards. In particular the upper bound on every
marked interval remains strict.

## 6. Reproducible checks

The rational code uses enclosing multiples of $10^{-9}$ for
square roots. The flag **bad** requests estimate (7), and
**narrow** requests one of the additional tests for (2).
No target or shift is sampled.

~~~python
from fractions import Fraction as F
from math import isqrt

pars = [
 (1,".028",20,"11/3",52),
 (2,".034",32,"3.70",80),
 (3,".033",40,"4.00",110),
 (4,".029",18,"11/3",75),
 (5,".035",60,"4.50",52),
 (6,".035",64,"4.60",70),
 (7,".035",72,"4.60",78),
 (8,".026",24,"3.70",101),
 (9,".026",66,"11/3",131),
 (10,".040",50,"3.70",45),
 (11,".040",36,"3.70",46),
]
c0,h = F('.0064'),F('.080')
def floor(v):
    return v.numerator // v.denominator
def lo(v):
    return F(isqrt(floor(10**18*v)),10**9)
def hi(v):
    z = lo(v)
    return z if z*z==v else z+F(1,10**9)

def maximize(cost,adj):
    def best(S):
        r = 0
        for i in S:
            A = adj[i]&S
            if cost[i]+sum(cost[t] for t in A)>r:
                r = max(r,cost[i]+best(A))
        return r
    return best({i for i,x in enumerate(cost) if x>0})

def initial():
    R = F('3.46')
    first, rest = [], []
    for j,r,chi,*_ in pars:
        stops = [0,F(r),F('.07'),F('.125'),F('.2'),F('.34'),
                 F('.63'),1+j*c0/(1-c0)]
        for a,b in zip(stops,stops[1:]):
            x,z = lo(j+a),hi(j+b)
            G = R**2/4-max(0,x-R/2,R/2-z)**2+a
            (rest if a else first).append((j,x,z,G,a))
    def gap(t,u):
        j,x,z,_,_ = t
        i,y,w,_,_ = u
        return max(0,x*y-(j if i==j else floor(z*w)))
    adj = [{l for l,u in enumerate(rest[:i]) if t[0]!=u[0]
            and gap(t,u)**2<t[4]*u[4]} for i,t in enumerate(rest)]
    v = [(48 if r[0]==9 else r[2]//2)-1 for r in pars]
    def check(S):
        base = sum(v[i]*(first[i][3]-sum(v[j]*gap(first[i],first[j])
                  for j in S if j!=i)) for i in S)
        cost = [max(0,t[3]-2*sum(v[i]*gap(t,first[i]) for i in S))**2
                /(4*F(t[4])) for t in rest]
        return base+maximize(cost,adj)
    def test(i,S):
        if i==len(first):
            return check(S)
        r = test(i+1,S)
        for j in S:
            L = 2*gap(first[i],first[j])
            if v[j]*L>=first[i][3] or v[i]*L>=first[j][3]:
                return r
        return max(r,test(i+1,S+[i]))
    val = R**2/4+test(0,[])
    assert val<138
initial()

def check(row,m,bad=False,narrow=False):
    j,r,chi,R,C = row
    d = {4:1,8:2,9:1}.get(j,j)
    R = F(R)
    t,X = lo(j),hi(j+F(r))
    s,S = m*lo(d),m*hi(d)
    b = c0 if d in (2,3) else F(0)
    tau = F('1.004') if b else F(1)
    if narrow:
        X = t/(1-c0)
        C = F('44.50')
        if j==4: chi = 16
    if bad:
        B = 6 if j==2 else 4
        K = F('1.04')*8*d/3
        b = F(0)
        A = B+hi(d)-K*(B-hi(d))*(1-c0)*F(m*m+1,2*d*m*m)
        J = K*(B-lo(d))/s
        assert A+J*(S+h)<=chi*t
        terms = [(A,J,1/(S+h),F(10)),(A,0,F(0),F(10))]
        C = {2:160,3:115,8:150}[j]
    else:
        terms = [(R,0,F(0),R)]
        if d<=3:
            A = R+2*tau/s
            terms += [(A,0,l/(S+h),l/((1-b)*s))
                      for l in range(1,1+floor(A*(S+h)))]
    q = (1-b)*t
    rows = []
    for a,k,left,right in terms:
        assert a<chi*q and a*10+k<100
        for p in range(1,floor(10*X)+1):
            x = p/X
            if narrow:
                x = (p-c0)/t if j==1 else min(p/t,(p-c0)/(t-c0))
            x = max(x,left)
            f = chi*q-a
            g = chi*(p-b)+k
            z = min(right,2*g/(f+lo(f*f+4*g)))
            if z<=x:
                continue
            spans = [(x,z,0)]
            for l in labels(d):
                u,w = l*lo(d),l*hi(d)
                Q = hi((d*l*l-c0)/(1-c0))
                nxt = []
                for y,v,L in spans:
                    if v<u or y>=w+h:
                        nxt.append((y,v,L))
                    else:
                        if y<Q:
                            nxt.append((y,min(v,Q),l))
                        if v>u+h:
                            nxt.append((max(y,u+h),v,0))
                spans = nxt
            for y,v,L in spans:
                Y = min(v,max(y,min(a/2,(p-b)/q)))
                G = Y*(a-Y)+k-chi*max(0,q*Y+b-p)
                if G<=0:
                    continue
                M = y*y-(d*L*L-1 if L else floor(v*v))
                assert M>0,(j,m,p,y,v)
                rows.append((y,v,L,M,G))
    adj = []
    for i,(x,z,L,M,G) in enumerate(rows):
        badset = set()
        for l,(y,w,H,N,_) in enumerate(rows[:i]):
            v = L*H*d-1 if L and H else floor(z*w)
            if max(0,x*y-v)**2<M*N:
                badset.add(l)
        adj.append(badset)
    val = maximize([(G+M)**2/(4*M) for _,_,_,M,G in rows],adj)
    if d<=3 and not bad:
        val += chi
    assert val<C

def labels(d):
    return range(1,1+{1:5,2:3,3:2,5:2}.get(d,1))
for row in pars:
    j = row[0]
    d = {4:1,8:2,9:1}.get(j,j)
    for m in (labels(d) if d<=3 else [1]):
        check(row,m)
        if d in (2,3):
            check(row,m,bad=True)
        if j in (1,4):
            check(row,m,narrow=True)
print("OK")
~~~
