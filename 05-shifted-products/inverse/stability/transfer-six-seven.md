# Transferring the ordinary rows 6 and 7

Use normalized units, $a_j=(j-c)/(1-c)$ for $j\ge1$,
$`Q_j=\sqrt{a_j}`$, $f(u)=\lfloor(1-c)u+c\rfloor$ and
$C(k)=\binom{k}{2}$. Take **any** minimum-sum list $y$ for a target
$`C(k)<N\le C(k+1)`$, omitting zeros. Keep every positive demand
$`m_{ij}=f(y_i y_j)`$ and let $x$ be an ordinary minimum-sum
realization of this same record, with $`x_i x_j\ge m_{ij}`$.
Write $B=\sum m_{ij}\ge N$ for the actual score.

**Theorem.** Suppose $k\ge12$ and $`0<c\le1/20`$. For $d=6$ or $7$
assume
```math
v_i=\sqrt d\,x_i=b_i+e_i,\qquad b_i=\lfloor v_i\rfloor,\qquad
E=\sum e_i\lt \begin{cases}7/15&d=6,\\1/4&d=7.\end{cases}
```
Then $y$ belongs to row $d$ of the
[full candidate table](../sharp/one-table.md). More precisely, put
```math
p=\sum b_i,\quad r=p\bmod d,\quad
H_d(p)=\frac{p(p-d)+r(d-r)}{2d},\quad
I=H_d(p)+1+\mathbf1_{\{r=0\}} .
```

* If $B\le I$, all $e_i$ vanish and $`y_i=a_{b_i}/Q_d`$ with
  $1\le b_i\le d$.
* Otherwise $d=6$, $r\ne0$, $B=H_6(p)+2$ and $y$ consists of
  $n=(p-2-5s)/6$ copies of $Q_6$, $s=8-r$ copies of $`h=a_5/Q_6`$
  and two copies of $1/h$.

This needs neither a lower bound on the multiplicity of a main
entry nor a bound on $ck$. It covers ties and overshoots.

## 1. Price of a record

Let $Q=Q_d$, $\tau=c/(d-c)$, $`\gamma=(d-1)\tau<.044`$,
$T=\sum y_i$ and $X=dT/Q$. The sampling bound gives
```math
k\lt \sum x_i=(p+E)/\sqrt d\le T\le k+1 .
```
The ordinary score $`\Phi=\sum_{i<j}\lfloor v_i v_j/d\rfloor`$
is at least $B$. By the
[ordinary table for rows 6 and 7](../../../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/main-value-root-6-or-root-7.md)
we have $\Phi\le H_d(p)+2$. If $`B>I`$, the row and residue are
as stated in the theorem, $\Phi=B$ and $E\ge2/5$.

Let $n_j$ count labels $b_i=j$. Use the following weights on
$`1\le j<d`$, in increasing order, and write $`q=\sum_{j=1}^{d-1}w_j n_j`$.
```math
\begin{array}{c|cccccc}
d& w_1&w_2&w_3&w_4&w_5&w_6\\ \hline
6&1&7/5&9/10&2/5&1/5&\\
7&1&5/6&2/3&13/20&1/3&1/6
\end{array}
```
We claim
```math
X\ge p+E-\gamma P,\qquad
P=1.013(q+E).                              \tag{1}
```
Indeed take [ordinary tight-edge weights](../finite-method.md)
$L_{ij}$ scaled to incident sums $v_i$, supported on
$`v_i v_j=d m_{ij}`$ with $`m_{ij}>0`$. On these edges the ratios
$`(d y_i/Q)/v_i`$ have product at least
$1-\tau(d/m_{ij}-1)$. Apply AM–GM with the weights. Since
$`2/(1+\sqrt{1-\gamma})<1.013`$, the loss from $p+E$ is at most
```math
1.013\tau\sum_{m_{ij}\lt d} L_{ij}(d/m_{ij}-1)
```
over the supported edges. Per unit of incident weight allow $d-1$
on label zero, $(d-1)w_j/j$ on $`1\le j<d`$ and zero above.
These cover each summand. An edge from $j$ to a label at least
$d$ has demand at least $j$. Between two positive low labels
the only possible tight pairs are $(1,5),(2,5),(2,3),(3,4)$
in row 6 and $(1,6),(4,5)$ in row 7, by the carry test in the
ordinary table. Direct substitution suffices on these pairs.
All allowances are at most $d-1$, giving (1).

## 2. A quadratic estimate before any merges

Put $m=\max(d,\max b_i)$ and
```math
R=2dB-p(p-d),\qquad J=2d\Phi-p(p-d).
```
Keep the theorem's strict cutoffs throughout. For each additional
bound $E\le e$ in the table, we use
```math
R\le J\le C+Lq-q^2-\max(0,m(m-d-2e)).                       \tag{2}
```

| $d$ | $e$ | $L$ | $C$ |
|---|---:|---:|---:|
| 6 | $7/15$ | 7 | 63 |
| 6 | .15 | 7 | 34 |
| 7 | $1/4$ | 7.5 | 76 |
| 7 | .15 | 7.5 | 64 |
| 7 | 0 | 7.5 | 48 |

Here is a verification. Call labels below, equal to and above $d$
small, middle and large. Write $B_S$ for the sum of small labels,
$F,G$ for the fractional sums on large and middle labels, and $J_S$
for $J$ on the small sublist alone. With
$`g_{ij}=d\lfloor v_i v_j/d\rfloor-b_i b_j`$, expand
$`J=\sum b_i(d-b_i)+2\sum_{i<j}g_{ij}`$. The small–middle and
middle–middle terms vanish. As in Step 1 of the ordinary table,
a middle neighbor $j$ of a large label $b_i$ satisfies
$`g_{ij}\le (b_i+e_i)e_j/(1-e_i)`$. On all other pairs involving
a large label use $`g_{ij}\le v_i v_j-b_i b_j`$. This gives
```math
J\le J_S+2F B_S+E^2+
\sum_{b_i\gt d}\left[
b_i(d+2E-b_i)+2e_i\left(-b_i+\frac{(b_i+1)G}{1-e_i}\right)\right].
                                                              \tag{3}
```
Since $`G/(1-e_i)\le E<1/2`$, the last parentheses are negative.
This retains the penalty for $m$ in (2).

For $r_{ij}=ij\bmod d$, the small part $`J_S+2F B_S+q^2-Lq`$
is
```math
\sum_{i=1}^{d-1} n_i\big[i(d+2F-i)+r_{ii}-Lw_i\big]
-\sum_{i,j=1}^{d-1}(r_{ij}-w_iw_j)n_i n_j+2d\,\#\mathrm{carries}.
                                                              \tag{4}
```
A carry means that a fractional increase raises the floor above
$`\lfloor b_i b_j/d\rfloor`$. The possibilities are the low tight
pairs listed in Section 1 except $(2,3),(3,4)$. Label zero makes
no contribution in (4).

In row 6 each participating one or two needs a five. Let $u$
be the largest error on a five. A participating entry of label
$i=1,2$ needs error at least $i(6/(5+u)-1)$. Thus the sum of
their labels is at most two. Otherwise the error is at least
$u+3(6/(5+u)-1)\ge.6$. For sum $j=0,1,2$ we have $F\le e-j/5$
by the same estimate. For $j=1$ the carry correction together
with the negative cross term against the participating one costs
at most $2.4n_5$. For $j=2$ it costs at most $4.8n_5$, covering
both one two and two ones.

The linear term of $n_1$ is nonpositive. Retain only the positive
cross terms in the rest of (4). With $`x,y,z,t=n_2,n_3,n_4,n_5`$
in that order and $f=e-j/5$, put
```math
(a,b,h,l)=(12+4f-1.4L,\ 12+6f-.9L,\ 12+8f-.4L,\
            6+10f-.2L+2.4j).
```
The resulting bound is
```math
ax+by+hz+lt-2.04x^2-2.19y^2-3.84z^2-.96t^2
+2(1.26x+.36z)y.
```
Four times its real maximum is
```math
\frac{a^2}{2.04}+\frac{h^2}{3.84}+\frac{l^2}{.96}
+\frac{(b+1.26a/2.04+.36h/3.84)^2}
{2.19-1.26^2/2.04-.36^2/3.84}.
```
The maxima for $e=7/15$ are below $62.4,53.6,46.6$.
For $e=.15$ only $j=0$ occurs and the maximum is below $33.4$.
Adding $e^2$ proves the row-6 bounds.

In row 7 at most one one participates, since
$u+2(7/(6+u)-1)\ge1/3$ for $u\ge0$ the greatest error on a six.
At most one four participates by the ordinary table's
$(4,5)$ test, which uses only the errors at the endpoints.
Indeed, for the smaller error $v$ of two participating fours and
the largest error $w$ on a five, $`2v+w<1/4`$ would give
$`(4+v)(5+w)<(4+v)(21/4-2v)\le21`$.
When there is any carry, $`F\le1/4-1/6<.085`$. Absorb the
cross term on each participating pair as in row 6, at total
cost at most $`2.44(n_5+n_6)`$. All remaining cross terms in
(4) are nonpositive and so is the term for $n_1$. With no carry
take $f=e$, $u=0$. With a carry take $f=.085$, $u=2.44$.
The sum of separate quadratic maxima is
```math
\frac14\sum_{i=2}^6
\frac{(i(7+2f-i)+r_{ii}-Lw_i+u\mathbf1_{\{i\ge5\}})^2}
{r_{ii}-w_i^2}.
```
This is below $75.5,63.5,47.8$ without carries in table order
and below $70.6$ with carries. Again add $e^2$.

## 3. Price comparisons and the two alternatives

Let $v\ge\sqrt d(k+1)$, with equality unless rounding up for a
finite check. Set $a=0$ for $B\le I$ and $a=.4$ for $`B>I`$,
so $E\ge a$. In the first case use the ordinary constructions
at $p$ from the table, with main labels $d$ filling the difference.
Their short words in residue order are
```math
\begin{array}{c|ccccccc}
6&2334&34&233&234&334&23&\\
7&3335&35&333&244&335&444&33 .
\end{array}
```
At labels $i,j$ between $1$ and $d$, the entries $`a_i/Q,a_j/Q`$
give the argument of the shifted floor
```math
\frac{ij}{d}+\frac{c(d-i)(d-j)}{d(d-c)} ,
```
so no floors decrease. The scaled cost of the word is
$p-\gamma w$, with $w=\sum(d-i)/(d-1)$ on its letters.
In the second case, once $p\ge100$, take the asserted row-6
tail. It scores at least $H_6(p)+2$ by the ordinary construction
with its two-unit low split. In detail each high scores five
against a main and four against another high, and each low
scores at least one against a high or a main.
Its scaled cost is
```math
p+\frac{12(1-c)}{5-c}-2-s\tau\lt p+.4 .
```
Use $w=0$ in this case.

In (1) we may use **any upper bound** $P$ for $1.013(q+E)$.
Since $X\le v\sqrt{1-\gamma}$ we always have
```math
E-a\le v-p-a-\gamma(v/2-P).                             \tag{5}
```
When the indicated construction fits, $X\le p+a-\gamma w$.
Therefore $P\ge w$ and, if $`w<v/2`$ and $P\le v/2$,
```math
E-a\le(P-w)\min\left(.044,\frac{v-p-a}{v/2-w}\right).
                                                  \tag{6}
```
This follows by intersecting (5) with $E-a\le\gamma(P-w)$.

We also use cheaper comparisons independent of these constructions.
Take $j=2,3,5$ and $h=(d-j)/(2j(d-1))$. For any upper bound
$g\ge\gamma$ with $`hg<1`$, put
```math
Z=\min\left(p+a,\frac{p+a-gP}{1-hg}\right),\qquad
l=\left\lfloor Z\sqrt{j/d}\right\rfloor .
```
When $`Z>0`$,
```math
\frac{jT}{Q_j}
=\sqrt{j/d}\frac{X}{\sqrt{1-2h\gamma}}
\gt \sqrt{j/d}\frac{p+a-\gamma P}{1-h\gamma}
\ge l .
```
The standard word at index $l$ in row $j$ costs at most
$lQ_j/j$, strictly less than $T$. For $j=5$, $5\mid l$ and
$l\ge5$, replace one main by labels $2,3$ to gain one.
Consequently
```math
B\ge H_j(l)+1+\mathbf1_{\{j=5,\ 5\mid l,\ l\ge5\}}.   \tag{7}
```

We now show that these comparisons imply
```math
\begin{array}{ll}
 B\gt I:& p\ge100,\quad E\lt .407,\\[2pt]
 B\le I:& E=0,\quad
 2p+R\gt U_d+2p/(20d-1),\qquad (U_6,U_7)=(169,240).
\end{array}                                                     \tag{8}
```
To force $E=0$ it suffices to show $`E(m+E/4)<1`$.
Indeed all pair products $`v_i v_j`$ are then less than one above
$`b_i b_j`$, so the rounded list realizes all demands at zero
shift. Ordinary minimality forces equality of the sums.

### The range $k\ge1000$

Here $`p>2448`$, and we take $v=\sqrt d(k+1)$. From
$B\ge C(k)+1$ and $p\le v$ we get
```math
R\ge-d(3-\sqrt d)k+d(1+\sqrt d)\gt -3.31k .
```
On the other hand $R\le33$. Since $`v-p<3.12`$,
```math
v-p\le\frac{d(3-\sqrt d)k-d(1+\sqrt d)+33}{2v-3.12-d}\lt .69 .
```
By (2),
```math
(m-4)^2+(q-4)^2\le108-R,\qquad
P=1.013(q+E)\le1.013(4.5+\sqrt{108+3.31k})\lt 2.03\sqrt k\lt p/5 .
```
Thus (7) for $j=2$ uses $Z=p+a$. With $z=(p+a)\sqrt{2/d}$,
we have $`B>(z-1)(z-3)/4`$ by $`l>z-1`$ and the formula for $H_2$.
This gives
```math
R\gt -(\sqrt{8d}-d-2a)p+1.5d-\sqrt{8d}\,a+a^2
\ge-(.93-2a)p .
```
For $a=.4$, (6) yields
```math
E-.4\lt \frac{2(.29)(1.013)}p(4.5+\sqrt{108+.13p})\lt .007 .
```
For $a=0$ the bound on $2p+R$ in (8) follows immediately.
Moreover
```math
m(q+E)\le
\frac12\big(\sqrt{108+.93p}+\sqrt{4^2+4.5^2}\big)^2\lt .62p
```
by the Euclidean triangle inequality. In (6) one may weaken
$w$ to zero. Thus $`E(m+E/4)<2(.69)(1.013)(.62)(1.02)<1`$.

### The range $`12\le k<1000`$

Here is the complete check using rational upper bounds.
For each index and branch start with the elementary range
$lo\le B\le hi$. The function `price` gives an upper bound on
$P$ by (2) using $B\ge lo$, with $-1$ for an impossible case.
Taking $m=d$ first drops the penalty. The function `refine`
applies (7) with $g$ from (5). The function `gap` gives (6)
or returns $-1$ for an impossible case. For $a=.4$ we check
$p\ge100$ before using (6).

On the integer branch we obtain $`E<.15`$, repeat (2) with this
cutoff and check $`E(m+E/4)<1`$ for every possible $m$. The loop
stops when the radicand becomes negative, after which it keeps
decreasing. We may now use $E=0$ in a final price comparison.
The output counts are $`[1,56,53]`$ and $`[0,8,7]`$, respectively
counting the positive case, the integer case before the loop,
and the integer case reaching the last inequality.

~~~python
from fractions import Fraction as F
from math import isqrt

def up(x):
    return F(isqrt(int(x*10**8))+1, 10000)

def H(d,p):
    return (p*(p-d)+(p%d)*(d-p%d))//(2*d)

def check(d,e0,L,C0,W):
    counts = [0,0,0]
    for k in range(12,1000):
        v = up(d*(k+1)**2)
        for p in range(isqrt(d*k*k),int(v)+1):
            r = p%d
            B = k*(k-1)//2+1
            I = H(d,p)+1+(r==0)
            for a,lo,hi,w in [(0,B,I,F(W[r],d-1)),
                              (F(2,5),max(I+1,B),H(d,p)+2,0)]:
                if lo>hi or p+a>v or (a and d==7):
                    continue
                e,C = e0,C0

                def price(m):
                    R = 2*d*lo-p*(p-d)
                    z = C+L*L/4-R-max(0,m*(m-d-2*e))
                    if z<0:
                        return -1
                    return F(1013,1000)*(L/2+up(z)+e)

                def refine(P):
                    if P<0:
                        return hi+1
                    g = F(44,1000)
                    if v/2>P:
                        g = min(g,(v-p-a)/(v/2-P))
                    bound = lo
                    for s in [2,3,5]:
                        h = F(d-s,2*s*(d-1))
                        Z = min(p+a,(p+a-g*P)/(1-h*g))
                        assert Z>0
                        l = isqrt(int(Z*Z*s/d))
                        bound = max(bound,H(s,l)+1+(s==5 and l%5==0 and l>=5))
                    return bound

                def gap(P):
                    if P<w:
                        return -1
                    assert w<v/2 and P<=v/2
                    return (P-w)*min(F(44,1000),(v-p-a)/(v/2-w))

                lo = refine(price(d))
                if lo>hi:
                    continue
                if a:
                    assert p>=100 and gap(price(d))<F(7,1000)
                    counts[0]+=1
                    continue
                assert gap(price(d))<F(15,100)
                e,C = F(15,100), (34 if d==6 else 64)
                m = d
                while price(m)>=0:
                    z = max(0,gap(price(m)))
                    assert z*(m+z/4)<1
                    m+=1
                counts[1]+=1
                e,C = 0,(34 if d==6 else 48)
                lo = refine(price(d))
                if lo>hi:
                    continue
                G = 2*p+2*d*lo-p*(p-d)
                assert G>(169 if d==6 else 240)+F(2*p,20*d-1)
                counts[2]+=1
    return counts

print(check(6,F(7,15),F(7),63,[12,5,10,9,8,7]))
print(check(7,F(1,4),F(15,2),76,[14,6,12,11,10,9,8]))
~~~

## 4. The integer case, including missing demands and oversized labels

By (8) we have $E=0$. Every label is positive, since no positive
entry of $y$ is isolated. Write $n$ for the number of main
labels $d$, $A=p-dn$, $`V=\sum (b_i-d)_+`$ and $h_0=\Phi-B$.
Consider the graph of all pairs meeting a main whose full
ordinary score is still demanded. At most $h_0$ such edges
are missing. We will show
```math
n-h_0\gt A/(d-c),\qquad n-h_0-3\gt V/(d-c).                 \tag{9}
```
Indeed $2p+R=2d(n-h_0)+2A+J$. By
[the lattice estimates, Section 4](infinitesimal-integers.md),
$4A+J\le U_d$. As $2cA/(d-c)\le2p/(20d-1)$, this proves
the first assertion by (8).

For the second, $J+2A+2dV/(d-c)\le111$. To see this,
each nonmain label $b$ has linear contribution
```math
b(d+2-b)+\frac{2d(b-d)_+}{d-c}.
```
This is nonpositive for multiples of $d$ above $d$.
For the remaining $l$ labels it is at most 16 in row 6 and
20 in row 7. The ordered remainders subtracted in $J$ total
at least $l^2-5l$ in row 6 and $l(l-1)$ in row 7.
For row 6 group residues as $`\{3\},\{2,4\},\{1,5\}`$, of
sizes $i,j,u$. Within groups the lower bounds are $3,2,1$,
and against the last group at least $3,2$. In particular
$3i^2+2j^2\ge(i+j)^2$. Both rows give an upper bound
$`21l-l^2<111`$. Now $`U_d>111+6d`$ proves (9).

Assign vertex weights $b_i-c$. By the
[independent-set criterion](infinitesimal-integers.md)
they are incident sums of nonnegative edge weights on this graph.
Indeed an independent set without a main has at least $n-h_0$
main neighbors, enough by (9). Suppose it contains $t\ge1$
mains and $u$ other vertices, with $z$ mains outside the set
and its neighborhood. Then
$\binom t2+t(z+u)\le h_0$. Its main neighbors outnumber its
mains by
```math
n-2t-z\ge n-h_0-3+u\gt V/(d-c)+u .
```
Thus the surplus main weight covers the other vertices as well.

On every edge of this graph the comparison entries $`a_{b_i}/Q`$
and $`a_{b_j}/Q`$ have product exactly $`a_{m_{ij}}`$.
Weighted AM–GM on the ratios of the actual entries to these
comparison entries gives $`T\ge\sum a_{b_i}/Q`$, with equality
only at the comparison list. If any $`b>d`$, split it into
$d,b-d$ repeatedly. This never decreases ordinary score and
strictly decreases the sum of the comparison entries. At the
end the shifted score is at least the ordinary score, giving
a contradiction. Thus all labels are at most $d$ and equality
is forced.

## 5. The positive offset in row 6

Here $\Phi=B=H_6(p)+2$, $29\le J\le33$ and $`E<.407`$.
Merge pairs with $`v_i v_j<6`$ until none remain. The integer
sum $p$ and error $E$ persist. The score cannot decrease,
and the ordinary table prevents any increase. Each merge
therefore preserves the total against every other entry.

On the merged list the ordinary table forces a $(2,5)$ carry.
Indeed its Step 3 bounds without this carry at $e=.4,7/15$
are $28,452/15$ before adding $e^2$. The maximum is convex
in the cutoff by its endpoint formulas. At $.407$ the result
is at most
```math
28+.105(452/15-28)+.407^2\lt 29 .
```
Also no label reaches eight. To check this, retain the large
penalty in (3) while keeping the term $-14F$ of the ordinary
table. For $7\le b_i\le12$ the product increase against a middle
label is at most $`12E<6`$. The middle gains vanish, so one can use
$-b_i$ in the last parentheses in (3). For $b_i\ge13$
those parentheses are at most $`-b_i+.407(b_i+1)<-7`$.
Even the table maximum $107/3+(7/15)^2$ minus
$8(8-6-2(.407))$ is below 29.

On a $(2,5)$ carry let the five have error $u$. The two
is at least $12/(5+u)$, so
```math
.407\gt E\ge u+12/(5+u)-2\ge .4+.52u .
```
Consequently the sum of errors outside the two is less
than $`.007+.48u<.014`$. Replacing the two by $12/5$ and
all other entries by their integer labels moves each by
less than $.014$. No score decreases. Indeed each projected
product is at least one below the next strictly larger
multiple of six, and $`14(.014)+.014^2<1`$. Maximality again
forces equality on all pairs. By the
[ordinary equality proof for row 6](../../../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/classification-at-right-endpoints.md),
the projected list consists of $12/5$, $s=8-r$ fives
and $n$ sixes. This local conclusion uses only $E=.4$
and $\Phi=H_6(p)+2$.

There was no original zero label, since $`.407(6.014)<6`$
would make it isolated. A merged six or five could only
have split as $1+5$ or $1+4$ respectively, by the product
condition. The former loses against another five because
$`1.014(5.014)<6`$ and $`5.014^2<30`$. The latter loses against
the low group since $`1.014(2.414)<6`$ and $`4.014(2.414)<12`$.
Hence only the low can split, into two ones. Against each
five they must then both score one, as $`1.407(5.014)<12`$.
All these ordinary scores are demanded because $\Phi=B$.

Finally let $v$ be the mean shifted entry on the sixes
and $D$ the total shifted mass on the fives. We have
$v\ge Q$, $vD\ge s a_5$, and the lows cost at least $2s/D$,
strictly more for a combined low because $`a_2>2`$.
For $D\ge sh$, use $T\ge nQ+D+2s/D$, increasing in $D$
on this interval. For $`D<sh`$, use
$T\ge D+s(na_5+2)/D$, decreasing up to $sh$.
These signs follow from $`h^2>4`$, $s\le7$, $n\ge 11$
and $`h<Q`$. Thus $T\ge nQ+sh+2/h$, with equality only
for all sixes equal to $Q$, all fives equal to $h$
and the two lows equal to $1/h$. This is the asserted list.
