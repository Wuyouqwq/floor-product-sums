# Main blocks for every minimizer from $k=1000$

Use $C(k)=k(k-1)/2$, $`C(k)<M\le C(k+1)`$ and normalized coordinates
as in the [earlier block estimate](anchor-upgrade.md). Thus
```math
a_j=(j-c)/(1-c),\qquad Q_j=\sqrt{a_j}\quad(j\ge1),\qquad
f(v)=\lfloor(1-c)v+c\rfloor,\qquad \ell(v)=v-f(v).
```

**Theorem.** For $k\ge1000$ and $`0<ck\le4`$, each minimum-sum
vector attaining at least $M$ meets one of the following tests.

* For some $d$ in the table, exact copies of $Q_d$ have total mass
  at least $\theta_d k$.
* The total mass outside $`[1,1.097]\cup[Q_4,2.097]`$ is below $0.24k$.

| $d$ | 2 | 3 | 5 | 6 | 7 |
|---:|---:|---:|---:|---:|---:|
| $\theta_d$ | .30 | .30 | .25 | .45 | .60 |

These estimates meet the hypotheses of
[integer concentration](integer-refined.md) and, for $`ck<6-2\sqrt2`$,
[nonintegral rescaling](rescale-refined.md).
We allow ties, a score above target, and mass exactly $k+1$.

Throughout, omit zeros. Let $T$ be the mass and $B$ the score.
By [sampling and the tight-edge weights](../finite-method.md),
$`k<T\le k+1`$, and the mass of a set with no internal tight edge
is at most that of all its possible tight neighbors. Write
```math
D=T^2-2B=\sum_i y_i^2+2\sum_{i\lt l}\ell(y_i y_l)\lt 3k.
```
Use $D'$ for this expression on a subset. For $N$ entries of mass
$S$ with $f(y_i^2)=j$, every pair scores $j$, hence
```math
D'=S^2-jN^2+jN. \tag{1}
```

## 1. Selecting an interval

We use the following constants. All finite checks are in Section 6.

| $j$ | $\rho$ | $\chi$ | $n$ | $R$ | $C$ |
|---:|---:|---:|---:|---:|---:|
| 1 | .033 | 84 | 1 | $17/3$ | 115 |
| 2 | .033 | 70 | 1 | 5.13 | 125 |
| 3 | .040 | 40 | 1 | 5.13 | 155 |
| 4 | .017 | 44 | 4 | $17/3$ | 155 |
| 5 | .035 | 70 | 1 | 4.5 | 65 |
| 6 | .033 | 80 | 1 | 4.9 | 100 |
| 7 | .033 | 106 | 1 | 5.3 | 155 |
| 8 | .023 | 62 | 3 | 5.13 | 212 |
| 9 | .025 | 76 | 2 | $17/3$ | 315 |
| 10 | .040 | 50 | 1 | 3.7 | 100 |
| 11 | .040 | 36 | 1 | 3.7 | 100 |

**Claim.** For some $j$ in the table at least $\chi/2$ entries
satisfy $f(y_i^2)=j$ and $y_i^2\le j+\rho$.

Suppose otherwise. Bound $R_0 T-D$ at $R_0=3.46$. Class zero
contributes at most $R_0^2/4$ by (1), classes $j\ge12$ at most
zero by the diagonal. Split each other class at $y^2=j+\eta$,
where $\eta=0.2$. For the entries above the split, (1) gives
```math
R_0 S-D'\le (R_0\sqrt{j+\eta}-j)^2/(4\eta).
```
Indeed for $S\ge N\sqrt{j+\eta}$ the maximum is at this lower
endpoint if $N\sqrt{j+\eta}\ge R_0/2$. Otherwise for $N\ge1$ it is
$R_0^2/4+jN(N-1)$, increasing up to $N=R_0/(2\sqrt{j+\eta})$.
Completing the square in $N$ at the lower endpoint proves the bound.

For the entries at or below the split put $v=\chi/2-1$,
$z=\sqrt{j+\rho}-\sqrt j$, and $`A_j=R_0\sqrt j-j`$.
At most $v$ entries have square at most $j+\rho$, so
$S-N\sqrt j\ge z(N-v)_+$. By (1) the contribution $R_0 S-D'$
is at most
```math
U_j=\max\left(A_jv+R_0^2/4,\
\max_{x\ge v}\{A_jx-(2\sqrt j\,x-R_0)z(x-v)\}\right).
```
It is also at most $b_jN$ for $`b_j=R_0\sqrt{j+\eta}-j`$.
Write $u_j$ for its positive part. For $`i>j`$ let $L_{ij}$ be
$`\{\sqrt{ij}\}`$ if $`(i+\eta)(j+\eta)<(\lfloor\sqrt{ij}\rfloor+1)^2`$,
and zero otherwise. Each cross loss between the two lower
subsets is at least $L_{ij}$. Thus all lower subsets together
contribute at most
```math
\sum_j u_j-2\sum_{i\gt j}L_{ij}\frac{u_i u_j}{b_i b_j}.
```
This expression is affine in each variable separately. Its maximum
on $`0\le u_j\le U_j`$ occurs at a corner. Using upper bounds for
$`U_j,b_j`$ and lower bounds for $L_{ij}$, the 2048 corners together
with the earlier contributions give $`R_0 T-D<450`$, contrary to
$`R_0 T-D>0.46k`$. This proves the claim.

## 2. Charging the omitted entries

Fix such a $j$ and write $j=d q^2$ with $d$ squarefree. Set $h=0.097$,
$c_0=0.004$. Use as $G$ all entries in
```math
[Q_{s^2},s+h],\qquad s=m\sqrt d\lt R,\quad m=1,2,\ldots .
```
These intervals contain the $\chi/2$ selected entries. They are
disjoint. For $d\le3$ all labels are at most 5, so
$`(s+h)(s'+h)<ss'+1`$. For $d\ge5$ we use only the diagonal and
the inequality $`(\sqrt d+h)^2<d+1`$ for the first label.
Write $s_i$ for the labels, $`A=\sum_G s_i`$, $`U=\sum_G(y_i-s_i)`$,
$W=T-A-U$ and $D_W$ for $D'$ on the omitted entries.

For each $i\in G$, define $r_i$ using a nonnegative function of
a product $v$. For $d=2,3$ put
```math
e(v)=(1-c)v+c\mathbf1_{\{v\ge1\}}-f(v).
```
For all other $d$ take $e(v)=\ell(v)$. In every case $0\le e(v)\le\ell(v)$.
Put
```math
r_i=\begin{cases}
\left\lfloor\sum_{l\notin G}e(y_i y_l)\right\rfloor & d\le3,\\
\sum_{l\notin G}e(y_i y_l) & d\ge5 .
\end{cases}
```
We claim
```math
D_W+2\sum_G r_i\ge RW-C . \tag{2}
```
In the case $d=1$ we also use (2) with $C=155$ whenever there are
42 members of $`[1,1/(1-c)]`$ or 22 members of
$`[Q_4,2/(1-c)]`$. For these two tests use the respective rows $j=1,4$
of the table, with the same $G$ for every $d=1$.

Choose $t$ among the $\chi/2$ selected entries to minimize the
sum of $e(ty)$ over omitted $y$. Then (2) follows if
```math
\sum_{y\notin G}\big(Ry-y^2-\chi e(ty)\big)
 -2\sum_{\substack{y,y'\notin G\\\text{unordered pairs}}}\ell(yy')
\le C-\chi\mathbf1_{\{d\le3\}} . \tag{3}
```
The sums count entries with their multiplicities. We may retain
only positive summands of the first sum and pairs of retained entries.

### A finite list of intervals for (3)

Let $p=f(ty)$, $a(y)=Ry-y^2-\chi e(ty)$. A retained entry has
$`0<y<R`$ and $p\ge1$ since $`\chi(1-c)\sqrt j>R`$.
Put $b=c_0$ for $d=2,3$ and zero otherwise. Let $q_0$ be
$1-b$ times a downward rounding of $\sqrt j$. For $p\ge1$,
```math
e(ty)\ge\max(0,q_0 y+b-p).
```
In fact $ty\ge1$ and using $c_0$ in place of $c$ weakens the bound.
Let $X$ be an upper bound for $t$, normally $\sqrt{j+\rho}$
rounded up. We have $p\le RX$ and $y\ge x=p/X$. In either
additional test at $d=1$ use $X=\sqrt j/(1-c_0)$ rounded up and
$x=(p-c_0)/\sqrt j$ rounded down, since $t\le\sqrt j/(1-c)$.
For $v=(p-b)/q_0$ and $F=\chi q_0-R$ we can take
```math
z=\min\left(R,\frac{2\chi(p-b)}{F+\sqrt{F^2+4\chi(p-b)}}\right),
\qquad G_0=\frac{R^2}4-\max(0,R/2-v,x-R/2)^2 .
```
Then $`x\le y<z`$ and $a(y)\le G_0$. The quadratic upper bound
$Ry-y^2-\chi(q_0y+b-p)$ is decreasing for $y\ge v$.
The check rounds $z$ upwards. It is harmless to include closed
endpoints in all the resulting intervals.

* If $p^2/j=l$ is integral, the check verifies that
  $`\sqrt l<R`$ and $z\le\sqrt l+h$. As $\sqrt l$ is a label of $G$,
  we have $`y<Q_l`$. Cap $z$ by an upper bound on $Q_l$, and set
  $L=l-1$ for the score bound within this interval. Between two
  such intervals with indices $p,p'$ use $pp'/j-1$ as score bound.
  Indeed $pp'/j$ is integral and $`Q_l Q_{l'}\le a_{pp'/j}`$ by
  $(\sqrt{ll'}-c)^2-(l-c)(l'-c)=c(\sqrt l-\sqrt{l'})^2$.
* Otherwise $L=\lfloor p^2/j\rfloor$ and the check verifies
  $`z^2<L+1`$ and $x\le v\le z$. Split $`[v,z]`$ into $n$ equal parts
  and extend the first down to $x$. Use $G_0$ for the first part.
  For each later part with left endpoint $u$ use
  $G=Ru-u^2-\chi(q_0u+b-p)$.

This gives intervals with endpoints $u,w$, an upper bound $G$ on
the summand and an internal score bound $L$. On each the within-pair
loss is at least $`m=u^2-L>0`$. For distinct intervals the cross loss
is at least $m'=\max(0,uu'-\lfloor ww'\rfloor)$, using the improved
score bound above for two integral indices.

### A smaller support for the quadratic bound

For counts $N_i$ in these intervals the left side of (3) is at most
```math
\sum_i ((G_i+m_i)N_i-m_i N_i^2)-2\sum_{i\lt l}m'_{il}N_iN_l.
```
We may maximize over real nonnegative counts. If two positive
counts have $`m'_{il}\ge\sqrt{m_i m_l}`$, vary them with
$`\sqrt{m_i}N_i+\sqrt{m_l}N_l`$ fixed. The quadratic is convex on this
line segment, so one endpoint is at least as good and removes a
count. Thus it suffices to check subsets with
$`m'_{il}<\sqrt{m_i m_l}`$ on every pair. Dropping their cross terms
gives the bound $`\sum_i(G_i+m_i)_+^2/(4m_i)`$ on each such subset.
The recursion in Section 6 verifies (3). In particular (2) holds
with the stated constants independently of the number of entries.

## 3. The large rows and the comparison at a cheaper price

For $`d>1`$ let $H$ denote the mass in $G$ on labels
$`s_i=m_i\sqrt d`$ with $m_i\ge2$, and $H_s$ the sum of these labels.
By the actual diagonal and (2),
```math
D\ge\sqrt d\,(T-W+H)+RW-C . \tag{4}
```
For $d=10,11$ this exceeds $3k$. Every member of the first interval
strictly above $Q_d$ has no tight edge to that interval. Its product
with any such entry lies strictly between $a_d$ and $a_{d+1}$.
Thus the tight-edge weights give exact mass at least $T-2(W+H)$.
If the asserted block is absent we have
```math
W+H\gt (1-\theta_d)k/2. \tag{5}
```
For $d=5,6,7$ the table has $R\ge2\sqrt d$ and
$`\sqrt d\,(1+(1-\theta_d)/2)>3+C/1000`$.
This contradicts (4).

For $d=1,2,3$ we use a cheaper comparison, retaining the $r_i$
in (2). For $d=1$ put $`m_i=s_i`$ and take $H_s$ to be the sum of
labels $s_i\ge3$. Let $`q_i=\sum_{l\notin G} f(y_i y_l)`$,
$`q_i'=q_i+r_i`$. Then $`q_i'=\lfloor y_iW\rfloor`$ for $d=1$.
For $d=2,3$,
```math
q_i'=\lfloor(1-c)y_i W+cN_i\rfloor,\qquad
N_i=\#\{l\notin G:y_i y_l\ge1\}.
```
In both cases $`q_i'\le y_i W`$. The scores within $G$ are at most
the products of the labels, so
```math
D\ge \sum_G \big(s_i^2+2s_i U+2(y_iW-q_i')\big)+U^2
        +D_W+2\sum_G r_i . \tag{6}
```

Put $\tau=Q_d/\sqrt d$, $b=T(1-1/\tau)$, $X=dT/Q_d$,
$p=\lceil X\rceil-1$, $\theta=X-p$ and
$J=\min(3,\sqrt d+2b+2\theta/\sqrt d)$. As in
[the earlier comparison](anchor-upgrade.md#3-comparing-with-a-cheaper-row)
we have $`D<JT`$. Indeed the row with $\lfloor p/d\rfloor$ copies of
$Q_d$ and $p\bmod d$ copies of $1/Q_d$ costs strictly less than $T$
and scores at least $p(p-d)/(2d)$. Thus
$`D<T^2-p^2/d+p\le(\sqrt d+2b+2\theta/\sqrt d)T`$.

A row passes if $`q_i'<m_iX-s_iA`$. Then
$`q_i'\le m_i p+m_i-1-s_i A`$ since $s_i A$ is integral.
Substitution gives
```math
s_i^2+2s_i U+2(y_iW-q_i')\ge J s_i+(m_i-1)(m_i d-2).
```
On a failing row the same bound holds with a subtraction of 2
provided
```math
q_i'\le m_iX-s_iA+(y_i-s_i)W . \tag{7}
```
Indeed (7) gives the lower bound $`s_i^2+2s_i b`$ on the left.
For $d=1$ condition (7) always holds. Section 4 establishes it
in the remaining cases under (5). Write $F$ for the label sum on
failing rows, and use $\kappa=2/3$ at $d=1$ and $0.70$ otherwise.
The extra term $`(m_i-1)(m_i d-2)`$ is nonnegative, and at least
$\kappa s_i$ on the labels counted by $H_s$. Since $JU-U^2\le9/4$,
(2) and (6) now give
```math
(R-3)W+\kappa H_s\le C+9/4+2F/\sqrt d . \tag{8}
```

## 4. Rows 2 and 3

Assume (5), so $`W+H>0.35k`$. Write $`y_i=Q_{s_i^2}+z_i`$ on $G$,
$`Z=\sum_G z_i`$ and $`P=\sum_G(Q_{s_i^2}-\tau s_i)`$.
By subtraction of squares, as in
[the low-entry estimate](anchor-upgrade.md#4-the-low-entries-that-can-affect-rounding-in-rows-2-and-3),
```math
P\ge\frac{3c}{8d}H_s,\qquad
\frac1\tau-\frac{(1-c)Q_{s^2}}s\ge c\,b_s,\qquad
b_s=\frac{1-c_0}2\left(\frac1d+\frac1{s^2}\right).
```
Consequently
```math
q_i'\le s_iW/\tau+c s_i L_i+z_iW,\qquad
L_i=N_i/s_i-b_{s_i}W .
```
We will show $`P>\tau cL_i`$ on every row. Since
$`m_iX-s_iA=s_i(W+P+Z)/\tau`$, this implies (7).
Moreover failure implies $`\tau z_iW>s_i Z`$, giving $F\le\tau W$
by summation, also for $Z=0$.

### If the shift correction is too large

Suppose to the contrary that $P\le\tau cL_i$ for some row of label
$s=m\sqrt d$. Since $H\le(1+h/(2\sqrt d))H_s$ and $`\tau<1.003`$,
```math
H\le1.04(8d/3)L_i .
```
Use $`b_*=7`$ for $d=2$ and $`b_*=5`$ for $d=3$. In (6) we may use
the actual diagonal on $G$ and all cross losses, giving
```math
D\ge\sqrt d\,T+b_*(W+H)
     -\left(\sum_{y\notin G}V(y)-D_W
                -2\sum_{i'\in G,\,l\notin G}\ell(y_{i'}y_l)\right),
```
where, with $`K=(b_*-\sqrt d)\,1.04(8d/3)`$,
```math
V(y)=a y+\frac K s\mathbf1_{\{y_i y\ge1\}},\qquad
a=b_*+\sqrt d-K b_s.
```
This follows by replacing $`(b_*-\sqrt d)H`$ by at most $K L_i$.
We bound the parenthesis by 800 for $d=2$ and 450 for $d=3$.
Both bounds contradict $`D<3k`$ because $`W+H>0.35k`$.

For $`y<1`$ we have $V(y)\le A_0 y$ where
$A_0=a+K(1+h/s)$. Thus class zero contributes at most $A_0^2/4$.
For the other classes $l=f(y^2)\ge1$ put $B_0=K/s$.
Here $`a<1.1`$, $`B_0<22`$. As $V(y)-y^2\le a y+B_0-y^2$,
we may ignore $l\ge30$ and all $l$ with $a\sqrt l+B_0-l\le0$.

For $jl$ nonsquare and $t=\lfloor\sqrt{jl}\rfloor$, entries
satisfying $`y^2<(t+1)^2/(j+\rho)`$ each have cross loss at least
$\sqrt{jl}-t$ against every selected entry. The check verifies
$\chi(\sqrt{jl}-t)\ge a\sqrt l+B_0-l$,
so they too may be dropped. The remaining entries have
$y^2\ge l+g$, where
```math
g=\begin{cases}
(t+1)^2/(j+\rho)-l & jl\text{ nonsquare},\\
2h\sqrt l+h^2 & jl\text{ square}.
\end{cases}
```
In the second case the check verifies $`\sqrt l<R`$, so the entry
lies above its interval. For $N\ge1$ entries in the class we have
$S\ge N\sqrt{l+g}$, and (1) gives
```math
aS+B_0N-D'\le
\big(a\sqrt{l+g}+B_0-l\big)N-gN^2
\le\frac{(a\sqrt{l+g}+B_0-l)_+^2}{4g}
```
since $`a<2S`$. Section 6 checks the total bound for each $m$.

### Finishing these rows

We have proved $F\le\tau W$. Thus (8) at $R=5.13$ gives
$0.70(W+H_s)\le212+9/4$ and $`W+H_s<307`$.
Now $`A\ge(T-W)/(1+h/\sqrt d)>0.64k`$, so $2AU\le D$
from (6) gives $`U<3`$. Hence $`W+H<310`$, contradicting (5).

## 5. The integer labels

Here $d=1$. If $U=0$ then $G$ consists only of exact ones, since $`c>0`$.
In particular $j=1$, and (2) and the actual diagonal give
$D\ge T+(R-1)W-115$, so $`W<0.46k`$. The
[exact-ones test](integer-upgrade.md#1-the-exact-ones)
gives the stable list, whose exceptional mass is less than 10.

Suppose $`U>0`$. Failure requires $`(y_i-s_i)W\ge s_iU`$, giving
$F\le W$. Therefore (8) yields
```math
W+H_s\le\tfrac32(C+9/4). \tag{9}
```
When $C\le155$ this is less than 236. Consequently
$`A\ge(T-W)/1.097>0.69k`$, so $2AU\le D$ gives $`U<3`$.
All mass outside the two asserted intervals is included in
$`W+H_s+U<239`$.

The remaining possibility is $j=9$. Initially (9) gives
$`W+H_s<476`$. Thus $`A>0.47k`$, $`U<4`$, and $H_s\ge3\cdot38=114$
from the selected entries. A member of $G$ above $s_i/(1-c)$
has no tight neighbor in $G$. Its products there exceed
$`a_{s_i s_l}`$ and are below $`s_i s_l+1`$. By the tight-edge
weights these members have mass at most $W$. Thus the narrow
intervals $`[1,1/(1-c)]`$ and $`[Q_4,2/(1-c)]`$ together have mass
at least $`T-2W-H_s-U>158`$. There must be 42 entries in the first
or 22 in the second. We may therefore reapply (2) with $C=155$
and the same $G$, completing the proof by (9).

## 6. Finite checks in rational arithmetic

The script below uses integer square roots to round outwards.
The initial test bounds all the corners in Section 1. The next
test constructs the intervals and bounds (3) on the reduced
supports. Its last two calls handle the narrow intervals of
Section 5. The final test bounds the correction in Section 4.
For $g=2h\sqrt l+h^2$ its downward rounding is valid even for
negative $a$, as the bound before maximizing in $N$ decreases
when the lower endpoint for $S$ increases.

~~~python
from fractions import Fraction as F
from math import isqrt

pars = [
 (1,".033",84,1,"17/3",115),
 (2,".033",70,1,"5.13",125),
 (3,".040",40,1,"5.13",155),
 (4,".017",44,4,"17/3",155),
 (5,".035",70,1,"4.5",65),
 (6,".033",80,1,"4.9",100),
 (7,".033",106,1,"5.3",155),
 (8,".023",62,3,"5.13",212),
 (9,".025",76,2,"17/3",315),
 (10,".040",50,1,"3.7",100),
 (11,".040",36,1,"3.7",100),
]

P = 10**9
def lo(x):
    return F(isqrt(int(x*P*P)),P)
def hi(x):
    return lo(x)+F(1,P)
def floor(x):
    return x.numerator // x.denominator

h = F('.097')
c0 = F('.004')
def core():
    R = F('3.46')
    eta = F('.2')
    far = R**2/4
    data = []
    for j,r,chi,*_ in pars:
        v = chi//2-1
        z = lo(j+F(r))-hi(j)
        A = R*hi(j)-j
        x = max(v,(A+(R+2*v*lo(j))*z)/(4*lo(j)*z))
        U = max(A*v+R**2/4, A*x-(2*lo(j)*x-R)*z*(x-v))
        data.append((U,R*hi(j+eta)-j))
        far += (R*hi(j+eta)-j)**2/(4*eta)
    def gain(S):
        g = sum(data[i-1][0] for i in S)
        for i in S:
            for j in S:
                b = isqrt(i*j)
                if i>j and (i+eta)*(j+eta)<(b+1)**2:
                    g -= 2*(lo(i*j)-b)*data[i-1][0]*data[j-1][0]/(
                        data[i-1][1]*data[j-1][1])
        return g
    assert far+max(gain([i+1 for i in range(11) if n>>i&1])
                   for n in range(2048)) < 450
core()

def blocks(j,r,chi,n,R,narrow):
    d = {4:1, 8:2, 9:1}.get(j,j)
    X = hi(j+F(r)) if not narrow else hi(j)/(1-c0)
    b = c0 if d in (2,3) else F(0)
    q = (1-b)*lo(j)
    assert chi*q>R
    for p in range(1, floor(R*X)+1):
        x = p/X if not narrow else (p-c0)/hi(j)
        v = (p-b)/q
        f = chi*q-R
        z = min(R,2*chi*(p-b)/(f+lo(f*f+4*chi*(p-b))))
        if z<=x:
            continue
        a = R**2/4-max(F(0),R/2-v,x-R/2)**2
        l,t = divmod(p*p,j)
        if not t:
            assert p/lo(j)<R and z<=p/hi(j)+h
            z = min(z,hi((l-c0)/(1-c0)))
            if z>x:
                yield p,x,z,l-1,a
        else:
            assert z*z<l+1 and x<=v<=z
            for i in range(n):
                u = v+i*(z-v)/n if i else x
                w = v+(i+1)*(z-v)/n
                G = a if not i else u*(R-u)-chi*(q*u+b-p)
                yield p,u,w,l,G

def check(j,r,chi,n,R,C,narrow=False):
    R = F(R)
    rows = list(blocks(j,r,chi,n,R,narrow))
    cost, adj = [], []
    for i,(p,x,z,l,G) in enumerate(rows):
        M = x*x-l
        assert M>0
        cost.append(max(0,G+M)**2/(4*M))
        bad = set()
        for t,(a,y,w,k,_) in enumerate(rows[:i]):
            L = floor(z*w)
            if p*p%j==a*a%j==0:
                L = p*a//j-1
            if max(0,x*y-L)**2<M*(y*y-k):
                bad.add(t)
        adj.append(bad)
    def best(S):
        return max((cost[i]+best(S&adj[i]) for i in S),default=0)
    res = best(set(range(len(rows))))+(chi if j in (1,2,3,4,8,9) else 0)
    assert res<C

for row in pars:
    check(*row)
for j,chi,n in ((1,84,1),(4,44,4)):
    check(j,0,chi,n,"17/3",155,True)

def low_check(j,r,chi):
    d = 2 if j==8 else j
    b = 7 if d==2 else 5
    q = F('1.04')*8*d/3
    k0,k1 = q*(b-hi(d)),q*(b-lo(d))
    for m in range(1,4 if d==2 else 3):
        a = b+hi(d)-k0*(1-c0)*F(m*m+1,2*d*m*m)
        B = k1/(m*lo(d))
        A = a+k1*(1+h/(m*lo(d)))
        assert 0<A and a<F('1.1') and B<22
        C = A*A/4
        for l in range(1,30):
            K = a*(hi(l) if a>=0 else lo(l))+B-l
            if K<=0:
                continue
            t = isqrt(j*l)
            if t*t==j*l:
                assert hi(l)<F('5.13')
                g = 2*h*lo(l)+h*h
            else:
                assert K<=chi*(lo(j*l)-t)
                g = (t+1)**2/(j+F(r))-l
            assert g>0
            G = a*(hi(l+g) if a>=0 else lo(l+g))+B-l
            C += max(G,0)**2/(4*g)
        assert C < (800 if d==2 else 450)
for j,r,chi,*_ in pars:
    if j in (2,3,8):
        low_check(j,r,chi)
print("OK")
~~~
