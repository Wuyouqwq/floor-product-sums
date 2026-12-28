# Transfer from an ordinary realization in row 5

**Theorem.** Suppose $12\le k\le999$, $`0<c<1/20`$, $ck\le1.91$.
In the notation of [the fixed-demand reduction](finite-tight.md),
take any normalized minimum-sum list $y$ for a target
$`C(k)<M\le C(k+1)`$, omitting zeros. Write $T=\sum y_i$ and use its **actual** pair
scores as demands, of sum $B\ge M$. Let $x$ be the ordinary minimum
realization of these demands. Suppose
```math
E=\sum_i\{\sqrt5\,x_i\}\lt 2/3 .
```
Then, up to zeros and permutation, $y$ is an integer partition in
label 5 or one of the fixed tails with its copies of $Q_5$ in
[the candidate table](../sharp/one-table.md), §1. No additional
hypothesis on the number of exact copies of $\sqrt5$ or $Q_5$ is
needed. The theorem applies separately to every minimizing list.

Write $a_d=(d-c)/(1-c)$, $`Q_d=\sqrt{a_d}`$,
$`t_i=\sqrt5\,x_i=b_i+f_i`$, $`b_i=\lfloor t_i\rfloor`$, and put
```math
p=\sum b_i,\quad W=\sum_{0\lt b_i\lt 5}(5-b_i),\qquad
X=5T/Q_5,\qquad R=10B-p(p-5).
```
The ordinary score $`\Phi=\sum_{i<j}\lfloor t_i t_j/5\rfloor`$
is at least $B$. Each vertex has a positive demand by minimality,
so $`t_i>0`$. By [sampling](../finite-method.md) and comparison with
$k+1$ ones,
```math
k\lt \sum x_i=(p+E)/\sqrt5\le T\le k+1,\qquad B\le C(k+1).
```
Every list reaching $B$ is a valid comparison for the minimum at $M$.

## 1. A lower bound from the ordinary tight edges

The ordinary weights scaled to incident sums $t_i$ are supported
on pairs of positive demand $`m=t_i t_j/5`$. By AM–GM on each such
pair, with edge weight $\lambda$, we have
```math
X\ge 2\sum \lambda\sqrt{1-\frac c{5-c}(5/m-1)}
\ \ge\ p+E-.205c(W+6.65E).                                    \tag{1}
```
Indeed only $`m<5`$ costs anything in the second inequality, and
rationalizing gives $`2/[(5-c)(1+\sqrt{1-4c/(5-c)})]<.205`$.
To pay $5/m-1$ assign vertex $i$ capacity
$`u_i=(5-b_i)\mathbf1_{0<b_i<5}+6.65f_i`$. We check
$`u_i/t_i+u_j/t_j\ge5/m-1`$.

A zero label alone pays at least 4. If one entry is at least 5,
the other pays at least $5/t_j-1$ with $j$ denoting the smaller
endpoint. For two positive low labels the tight product is a
multiple of 5 strictly above $`b_i b_j`$. Thus
$`L=f_it_j+f_jt_i\ge1`$. After multiplication by $`t_it_j`$ the
required inequality reads
```math
(5-t_i)(5-t_j)\le7.65 L .
```
The left side is at most $`(5-\sqrt5)^2<7.65`$ by AM–GM and
$`t_it_j\ge5`$. This proves (1).

## 2. Bounding the low labels before merging

The following estimates use the original entries.
```math
\begin{array}{ll}
 48R+3W^2-76W\le2544, & E\lt 2/3,\\
 16R+W^2-22W\le160, & E\lt 1/4,\\
 W\le27, & E\lt 2/3,\ R\ge10,\\
 W\le10, & E\lt .324,\ R\ge14 .
\end{array}                                                       \tag{2}
```
Here are details and integer verification. Let $x,y,z,w$ in the
code count labels $1,2,3,4$ respectively, let $q=x+2y+3z+4w$
and $r_0=4x+6y+6z+4w$. Use
```math
R\le\sum b_i(5-b_i)+2\sum_{i\lt j}
           (5\lfloor t_it_j/5\rfloor-b_i b_j).
```
For $`E<e\le2/3`$ the bound in [the row-5 count](../maxgain/rescale-refined.md),
§6, is $R\le11+r_0+2eq-\mathrm{loss}(2,1,2,4)$.
Here is the accounting. Apply the [large-label inequality](../../../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/main-value-root-3.md),
(1) with divisor 5 and large set $b_i\ge6$. If $F$ is the error
sum on that set, the bound adds $2qF$ to the expression on the
other labels, plus one bracket per large entry $b+f$,
```math
b(5+2E-b)+2f\left(1-\frac{(b+1)(1-E)}{1-f}\right)
\le b(5+2e-b).
```
For labels at most 5 the class-5 pairs have zero gain. Bounding
the other product increases by $`b_i f_j+b_j f_i+f_i f_j`$ costs
at most $2q(E-F)+E^2$, and we can still subtract the remainders
on guaranteed noncarrying pairs. Thus the two linear costs total
$2qE$. The brackets are negative for $b\ge7$. Among entries of
label 6 at most four errors reach $1/6$. The other $m$ have mutual
gain $-1$ per ordered pair since $`(6+1/6)^2<40`$, so we can subtract
$m(m-1)$ from the large-label bound, which used nonnegative
product increases on these pairs. The brackets and square error
therefore cost at most $`2(4+m)-m(m-1)+4/9<11`$.
At $e\le.324$ all large brackets are negative and 1 suffices
for the square error.

On labels below 5 the possible carries are $(1,4),(2,4),(2,2),(3,3)$.
At most two entries of label 1 and one of label 2 can carry
against a 4. Among three or two such endpoints respectively, the
smallest error $f$ gives
$`(1+f)(4+2/3-3f)<5`$ or $`(2+f)(4+2/3-2f)<10`$.
For self-pairs of classes 2 and 3 exclude up to two and four
errors reaching $\sqrt5-2,\sqrt{10}-3$ respectively. The function
`loss` subtracts the guaranteed remainders on ordered pairs.
At $e=.324$ only $(1,4)$ remains, with at most one label-1 endpoint
since $`(1+f)(4+.324-2f)<5`$ for $0\le f\le.162$.
At $e=1/4$ none can carry.

The first loop checks the two quadratic bounds. For the two
left sides in its assertions, increasing $x\ge2$ by one changes
them by $-120(y+2z+3w)$ and $-40(y+2z+3w)$ respectively.
Expanding the other forward differences gives these upper
bounds when the incremented variable starts at 30 or above.

| Variable | First assertion | Second assertion |
|---|---:|---:|
| $y$ | $983-330y$ | $55-110y$ |
| $z$ | $1876-360z$ | $80-120z$ |
| $w$ | $441-90w$ | $75-30w$ |

In the first $w$ difference use $24x-384(x-2)_+\le48$ and
$18y-288(y-1)_+\le18$. Thus truncating the four counts at
$2,30,30,30$ cannot lower either expression.

For the second loop $R\ge10$ implies $n=x+y+z+w\le26$.
Indeed at most five errors reach $1/8$. All remaining mutual pairs
of positive low labels lose at least one per ordered pair, giving
$R\le11+11n-(n-5)(n-6)$ when $n\ge6$.

~~~python
from itertools import product
def P(j):
    return j*(j-1)

def loss(a,b,h,t):
    return (P(x)+4*P(max(y-h,0))+4*P(max(z-t,0))+P(w)
            +4*x*y+6*x*z+2*y*z+4*z*w
            +8*max(x-a,0)*w+6*max(y-b,0)*w)

for x,y,z,w in product(range(3),range(31),range(31),range(31)):
    W=4*x+3*y+2*z+w
    r0=4*x+6*y+6*z+4*w
    q=x+2*y+3*z+4*w
    R=3*(11+r0-loss(2,1,2,4))+4*q
    R2=2*(1+r0-loss(0,0,0,0))+q
    assert 16*R+3*W**2-76*W<=2544
    assert 8*R2+W**2-22*W<=160

for x,y,z,w in product(range(27),repeat=4):
    if x+y+z+w>26:
        continue
    W=4*x+3*y+2*z+w
    r0=4*x+6*y+6*z+4*w
    q=x+2*y+3*z+4*w
    if 3*(11+r0-loss(2,1,2,4))+4*q>=30:
        assert W<=27
    if 1000*(1+r0-loss(1,0,0,0))+648*q>=14000:
        assert W<=10
~~~

## 3. Comparing prices

Write $r=p\bmod5$, $H=H_5(p)=(p(p-5)+r(5-r))/10$ and $z=B-H$.
By the [ordinary row-5 theorem](../../../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/main-value-root-5.md),
$z\le3$. Use its zero-offset branch for $z\le0$ or $z=1,r=0$,
and its positive-offset branch otherwise. The latter has
$E\ge1/4,3(\sqrt{10}-3),4(\sqrt{10}-3)$ for $z=1,2,3$
respectively, and $z=3$ requires $r=2,4$.

Every upper comparison below has the form $X\le p+a-uc$.
The baseline gives $\sqrt5(k+1)(1-.4c)$ by
$\sqrt{(1-c)/(1-c/5)}\le1-.4c$.

* On the zero branch take a longest partition at index $p$ reaching
  $B$, with $W_0=5n-p$. Its price gives $a=0,u=W_0/5$.
* For a positive offset take the [printed tail](../seven-rows.md)
  of that bonus and residue. All fit since $p\ge26$ and the only
  tail with label sum above 26 has sum 30 in residue zero. Their
  scores persist by [the middle comparison](../sharp/selection-middle.md),
  §1. Use the offset at zero for $a$. For $s$ highs and $m$ lows
  of reciprocal type take $u=s/5+15m/16$.
  For $E_{s,t}$ take $u=.47s+.6t$. These follow by differentiating
  the offsets there, with the absolute derivatives smallest at zero.
* At $d=2,3$ take the longest integer test at the first baseline
  index $q$ reaching $B$. Put $W_0=dn-q$, $\delta=(5-d)/(10d)$.
  Its price in the units of $X$ is at most
  $`\displaystyle q\sqrt{5/d}\big(1-(\delta+W_0/(dq))c\big)`$
  since $\sqrt{(1-c/d)/(1-c/5)}\le1-\delta c$ and
  $(1-\delta c)/(d-c)\ge1/d$.
  For $B=C(k)+j$, $j=1,2$, use also the label-4 test
  $\sqrt5(k+1/2+j/6)(1-c/40)$ as an upper bound,
  by the decreasing offset and the same radical inequality.

The code below checks these affine bounds against (1) and (2).
Scale all errors and line coefficients by $D=10^6$ and round
upper bounds outwards. Given $`E<e/D`$ and $W\le w$, the necessary
condition for $E\ge t/D$ is
$t\le a+(v-u)c$ on each scaled line, with
$v\ge .205(Dw+6.65e)$. Intersect these half-intervals on
$`[\mathrm{cl}/D,1/20]`$, using just integer numerators and
denominators. Thus failure proves strict exclusion, including ties.
The function `bound` takes the upper root in (2).
Use the blocks beside [inverse.py](../inverse.py) and
[the complete longest-partition test](../sharp/longest-ties.md).
The assertions on the partitions will be used in §4.

~~~python
from math import isqrt
from inverse import inverse_word, main_index
from sharp.longest import longest
D=10**6

def W0(d,p,B):
    a,l=inverse_word(d,p,B)
    return (d-1)*l+sum(d-int(j) for j in a)

def up(u,v=1):
    return isqrt(5*u*u*D*D//v)+1

def possible(e,w,t,cl=0):
    # Test E >= t/D and c >= cl/D, given E < e/D and W <= w.
    v=(205*(100*D*w+665*e)+99999)//100000
    l,m,h,n=cl,D,1,20
    for a,u in lines:
        # E*D <= a+(v-u)*c
        if u<v:
            if (t-a)*m>(v-u)*l:
                l,m=t-a,v-u
        elif u>v:
            if (a-t)*n<(u-v)*h:
                h,n=a-t,u-v
        elif a<t:
            return False
    return l*n<=h*m

def bound(a,b,h):
    return (b+isqrt(b*b+4*a*(h-16*a*R)))//(2*a)

def check():
    global R,lines
    pos=set()
    count=0
    for k in range(12,1000):
        L=k*(k-1)//2
        C=up(k+1)
        for p in range(isqrt(5*k*k),isqrt(5*(k+1)**2)+1):
            r=p%5
            H=(p*(p-5)+r*(5-r))//10
            for B in range(L+1,min(L+k,H+3)+1):
                R=10*B-p*(p-5)
                z=B-H
                if z==3 and r not in (2,4):
                    continue
                integer=z<=int(r==0)
                lines=[(C-D*p,2*C//5)]
                if integer:
                    lines.append((0,D*W0(5,p,B)//5))
                    w=bound(3,76,2544)
                else:
                    w=27
                    if z==1:
                        a,u=250000,937500+200000*(6-r)
                    elif z==2 and r in (0,2,3):
                        a,u=500000,1875000+200000*{0:7,2:5,3:4}[r]
                    else:
                        s=z+1
                        a,u=162278*s,470000*s+600000*(r==(1 if z==2 else 4))
                    lines.append((a,u))
                if not integer or possible(666667,w,100000):
                    for d in (2,3):
                        q=main_index(B,d)
                        A=up(q,d)
                        t=(5-d)*q+10*W0(d,q,B)
                        lines.append((A-D*p,A*t//(10*d*q)))
                    if B-L<=2:
                        A=up(6*k+3+B-L)//6+1
                        lines.append((A-D*p,A//40))
                if integer:
                    assert not possible(666667,w,250000)
                    assert not possible(250000,bound(1,22,160),100000)
                    count+=1
                    parts=longest(5,p,B)
                    assert parts and 5*sum(parts[0])-p==W0(5,p,B)
                    for x,y,z0,w0,m in parts:
                        assert w0==0 and z0<=1
                        A=p-5*m
                        h=5*m*(m-1)//2+A*m+y*z0-B
                        assert h>=0
                        assert m-h>=3 and 5*(m-h)>A
                    continue
                low=(0,250000,486830,649110)[z]
                if not possible(666667,w,low):
                    continue
                pos.add((k,p,B,z))
                if z==1:
                    assert not possible(666667,w,324000)
                    assert not possible(324000,10,270000)
                    assert p>=42
                else:
                    assert z==2
                    assert not possible(666667,w,512000)
                    assert not possible(666667,w,low,8000)
                    assert p>=90
    print(count,len(pos),min(pos),sorted(set(x[0] for x in pos if x[3]==2)))
check()
~~~

The output is `81409 57 (18, 42, 157, 1) [40, 52, 383, 405, 518, 540]`.
All 81,409 zero-branch triples have $`E<.10`$. Of the positive cases
57 pass the first comparison, with the following necessary bounds.

| $z$ | $p$ | $E$ | Additional condition |
|---:|---:|---:|---|
| 1 | $\ge42$ | $`<.270`$ | |
| 2 | $\ge90$ | $`<.512`$ | $`c<.008`$ |
| 3 | | | impossible |

## 4. The integer case

We first show $E=0$. Split every label $b=5h+r$ into $h$ fives
and, if $`r>0`$, one $r$. Drop zero labels. If $`b>5`$ this earns
internal score $5C(h)+hr\ge b/6$. The external score between
groups is $`\lfloor b_i b_j/5\rfloor`$.

Here are the loss bounds, as in [direct splitting](../maxgain/rescale-upgrade.md),
§2. Put $`U=\sum_{b_i>5}b_i`$ and $`u=\sum_{b_i\le5} f_i`$.
Two labels at most 5 lose nothing since $`5E+E^2/4<1`$.
A loss of $m\ge1$ satisfies
$`m\le b_i f_j+b_j f_i+f_i f_j`$ by the integer gap.
For a fixed $`b_j>5`$ its total loss against labels at most 5
is therefore at most
```math
b_j u/(1-(5+E)f_j)\le b_j(u+f_j)
```
using $`(5+E)(u+f_j)<1`$. Between larger labels the sum is at
most $`\sum_{b_j>5} b_j(E-u-f_j)+E^2/2`$.
Thus $`U>0`$ gives total loss at most $`UE+E^2/2<U/6`$.
In all cases the split partition reaches $B$.

Its displacement parameter is at least $W$ so
$X\le p-cW/(5-c)$. By (1),
```math
(1-.205\cdot6.65c)E\le .005cW .
```
Let $`b_*=\max b_i`$. The ordinary diagonal bound yields
$`b_*^2\le 5((k+1)^2-2B)<16k`$. From $`R>-15k`$ and (2)
we get $`W\le11+\sqrt{281+240k}<20\sqrt k`$.
Consequently $`b_*E+E^2/4<1`$ using $ck\le1.91$, $`c<1/20`$.
Rounding the original entries to $b_i$ now preserves every
ordinary demand, so ordinary minimality gives $E=0$.

For completeness, let $n$ be the number of positive labels and
$s=\sum\lfloor(b_i-1)/5\rfloor$. If $`s>0`$, the
[oversized-label estimate](explicit-continuation.md), §3, gives
```math
\sqrt{(1-c)(5-c)}\,T
\ge p-c(n+s/2)-.64 c^2p/(8(1-c)).
```
Indeed the correction to the first-order coefficient is at most
$s/2$ by primality. In the squared difference of the two radicals
use $(1/5-1/m)^2\le.64$ at each tight demand $m$ and sum weights
of total $p/2$. As $cp\le1.91\sqrt5(1+1/12)$ the last error
is below $c/2$. This contradicts the split price $p-c(n+s)$
in these units.

Now all labels are at most 5. The same inequality with $s=0$
forces the partition to have the longest possible length, since
one more part would save $c$. Write $m$ for its number of fives,
$A=p-5m$, $h=\Phi-B$. The assertions in §3 verify
$m-h\ge3$ and $`5(m-h)>A`$ for **every** longest partition.
They use $w_0=0$ fours and at most one three, and hence $y z_0$ for
the internal score among the low labels.

The ordinary tight graph of retained demands has all edges from
mains to other vertices except at most $h$ missing edges, and
no low-low edges. It supports incident weights $b_i-c$ by the
[independent-set criterion](infinitesimal-integers.md), §1.
Indeed a nonempty set of lows has at least $m-h$ main neighbors
and its total weight divided by $5-c$ is at most $A/5$.
For an independent set containing $t\ge1$ mains and $r$ lows,
let $z$ mains lie outside the set and its neighbors. Then
$C(t)+t(z+r)\le h$ gives
```math
m-2t-z\ge m-h-2t+C(t)+r\ge r .
```
Thus the neighboring mains alone suffice. Weighted AM–GM on the
ratios to $`a_{b_i}/Q_5`$ proves that these coordinates uniquely
minimize the shifted demands, as all edges in this graph are tight
there. This proves the integer conclusion.

## 5. The positive case

Apply the ordinary mergers and class-5 deletions in
[the enlarged row-5 check](../maxgain/rescale-further.md), §7.
This step uses only ordinary products and the total error, so
$t_i$ here play the role of the ordinary coordinates in that check.
Our bounds $.270,.512$ are strictly below its cutoffs $25/84,44/84$.
For $z=1$ the reduced labels are one 1 and two through five 4s.
For $z=2$ they are one 2 and two through seven 4s, or three 3s
with optionally one 2. The extra prospective core $(2,4^4,7)$
is excluded by the same projection. Here are the details for
applying that argument to the actual demands.

* The rational patterns require a carry between labels $z$ and 4.
  Put $\varepsilon=z/4$, $\eta=.020,.012$ for $z=1,2$ respectively.
  The pair $z+u,4+v$ has product at least $5z$ and
  $`u+v<\varepsilon+\eta`$. Hence $u+v\ge\varepsilon$ and
  $`v\le4\eta/(4-z-\varepsilon-\eta)<.033`$.
  Assign ideals $5z/4,4$ and integer parts on the remaining groups,
  including deleted fives. Every error from its ideal is below $.033$.
  The extra core also needs a $(2,4)$ carry, since without it only
  the five edges to 7 could carry. Its projection has score 49
  against a requirement $H_5(25)+2=52$.
* The three entries of label 3 must have all mutual scores two.
  Each pair thus sums to at least $2\sqrt{10}$. The excess of
  their total over $3\sqrt{10}$ is below $.026$, so each entry
  is at most $\sqrt{10}+.026$ and by the product constraints
  exceeds $\sqrt{10}-.026$. Use ideal $\sqrt{10}$ on these
  groups and integer parts elsewhere.

Restore any deleted fives as whole groups after the last merge.
At deletion each scored the other label against each remaining
group, and later merges add labels exactly. Superadditivity
of the floor therefore gives at least the original total score
on all these groups together. Each internal pair of a merged
group scored zero, since the two children at their merger had
product below 5.

The next strictly larger multiple of 5 lies at least one above
each ideal product, and $`14(.033)+.033^2<1`$. No group score can
fall on projection. Each surviving ideal pattern, with its
deleted fives restored, scores exactly $B$. Thus there is equality
at every step from actual demands to ordinary scores to merged
scores to projected scores, including on each pair of groups.

The [reverse-split table](../maxgain/rescale-upgrade.md), §6, applies
with $.033$ in place of $.026$. No zero label can have a positive
edge since $`.533\cdot5.033<5`$ once the extra core is excluded.
For the rational patterns the splits $4=1+3,4=2+2,5=1+4$
respectively lose against the low, another 4, and a 4. For the
irrational patterns $2=1+1,3=1+2,5=1+4$ each lose against a
$\sqrt{10}$ group. Thus only the rational $5/2$ low can split
into two label-1 entries. Both must score one against each high.

It remains to minimize these fixed demands at $c$. For the irrational
patterns use three $Q_2$, with optional $`a_2/Q_5`$ supported against
the main clique of $Q_5$. Both cliques have at least three vertices,
with positive residual weight at every main after distributing
the optional low weight equally. For a rational pattern take the
$s$ highs $`h=a_4/Q_5`$ and total low mass $L$ equal to $z/h$
for separate unit demands or $a_2/h$ for a combined two-unit
demand. The latter is strictly dearer than $2/h$.
Here $`sh>L`$ and $`nQ_5>sh-L`$ for the $n$ mains, since $p\ge42$
at $z=1$ and $p\ge90$ at $z=2$. Support $L$ between lows
and highs, $sh-L$ between highs and mains, and the rest on
the main clique, distributing each weight uniformly. Weighted
AM–GM gives the stated costs as lower bounds with equality only
at the specified coordinates.

At $z=2$ the smaller or redundant high counts require one last
comparison. Two highs may be exchanged for seven highs by removing
four mains, preserving $p$ and $B$ and strictly decreasing the
offset by $5c/(5-c)$. For $s=3+3t$, $t=0,1$, compare to $E_{3,t}$
at the same index. For $`0<c<.008`$ the reciprocal offset is at
least $.5-(2.5+.6t)c$ by differentiation, whereas $E_{3,t}$ has
offset at most $.48684-(1.41+.6t)c$ by §3. The latter is strictly
smaller. The remaining tails are exactly the permitted types in
row 5, completing the transfer.
