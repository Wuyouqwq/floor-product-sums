# A sharp two-point bound for arbitrary finite tails

Let $`0\le c<1`$, $f(v)=\lfloor(1-c)v+c\rfloor$, and
$a_j=j+(j-1)\delta$, where $\delta=c/(1-c)$. For a finite list of
nonnegative reals $y_i$, put

```math
b_i=f(y_i),\quad e_i=y_i-b_i,\quad A=\sum_i b_i,\quad E=\sum_i e_i,\quad
g_{ij}=f(y_i y_j)-b_i b_j,\quad C(b)=\binom b2.
```

We study $`K=\sum_{i<j}g_{ij}-\sum_i C(b_i)`$ under the strict condition
$`E<1`$. Then $`0\le e_i<1`$ and $`b_i=\lfloor y_i\rfloor`$.
Delete an entry whenever $`\sum_{j\ne i}g_{ij}\le C(b_i)`$, so that
$K$ cannot decrease. Call a list **reduced** if no such deletion is possible.

**Theorem.** Every tail has $K\le2$. If $K=2$, every sequence of deletions
ending in a reduced list preserves $K$ throughout and ends in one of the
following two cases, with entries in nondecreasing order.

1. The integer parts are $(1,1,2)$. All three gains are one.
2. The integer parts are $(2,2,2,2)$. Either all gains are one, or
   $g_{12}=0$, $g_{34}=2$ and the other four gains are one.

In particular, the four-entry case always has a perfect matching of positive
gains. These conclusions include $c=0$. The bound and the necessity of the
two patterns use only that the scores are integers in $`[0,v]`$ at input $v$,
except for the assertion $g_{12}\ge0$ in the four-entry case and the ordering
of gains, which follow here from $`a_2^2\ge a_4`$ and monotonicity.

## Proof

Suppose a reduced list has $K\ge2$. Write $m=\max b_i$,
$`L=\{i:b_i\in\{1,2\}\}`$, $`s=|L|`$, $`z=\sum_{b_i=0}e_i`$, and
$`D=\sum_i b_i(3-b_i)/2`$. We have $`A>0`$, as a list with $A=0$ scores zero.
The products of two entries with $b=0$ score zero. Expanding the other
products gives

```math
K\le D-A(1-E)-\sum_i b_i e_i+
       \frac{E^2-z^2-\sum_{b_i\gt 0}e_i^2}{2}\lt D\le s. \tag{1}
```

Indeed, $`(E^2-z^2)/2\le E-z\le\sum b_i e_i`$. Thus $s\ge3$.

Choose $i\in L$ with least $e_i=t$ in $L$ and put $p=b_i$. Its incident
gains sum to at least $C(p)+1=p$. Select $p$ positive units of gain,
allowing two units on one edge, and let $J$ be the set of distinct neighbors
used. Define

```math
a=|J\cap L|,\quad W=\sum_{j\in J}(b_j+p\,\mathbf1_{j\in L}),\qquad
R=\sum_{j\notin L\cup J}e_j .
```

Since $`g_{ij}\le(p+t)e_j+b_jt`$,

```math
1\gt E\ge R+(s-a)t+\frac{p-t\sum_{j\in J}b_j}{p+t}.
```

Consequently $`t>0`$ and

```math
R\lt \frac{t}{p+t}\bigl(1+W-ps-(s-a)t\bigr),\qquad
ps\le W\le p\max(m,2+p). \tag{2}
```

The lower bound on $W$ uses integrality. If $m\ge4$, then $s\le m$,
so (1) gives $`K<s-m(m-3)/2\le2`$, a contradiction. Hence $m\le3$ and
$`s\in\{3,4\}`$. In (2) the set $J$ has exactly $p$ members, all with positive
integer parts, as one neighbor contributes at most $2+p$ to $W$.

**No zero integer part survives.** Such an entry would need a positive
edge, so its value exceeds $1/4$. It is included in $R$, forcing $`t<1/4`$.
When $p=1$, (2) gives $`R<t`$ as $W\le3$. For $p=2$ it also gives $`R<t`$
unless $s=3$ and $W=8$. In that exception the three members of $L$ all have
integer part two. The smallest makes products at least five with the other
two, so all three pair products are at least five. Their sum is at least
$3\sqrt5$, leaving less than $`7-3\sqrt5<1/3`$ in total error outside $L$.
An entry of integer part zero cannot then score with any member of $L$,
whose value is below three, or with an outside entry $b+v$, since their
product is less than $(1/3-v)(3+v)\le1$.

**No threes survive.** With $z=0$, (1) yields

```math
K\lt s-\tfrac12-\sum_i(b_i-1)e_i-\tfrac12\sum_i e_i^2, \tag{3}
```

using $`-A(1-E)-E+E^2/2<-1/2`$. Suppose there are $r\ge1$ threes and
take one with least error $v$ among them. Its incident gains satisfy

```math
4\le\sum_{j\ne i}g_{ij}\lt
(3+v)(1-v)+(A-3)v\le3+(3r+2s-5)v.
```

If $s=3$, this implies $`rv>1/4`$, contradicting (3). If $s=4$ it implies
$`rv>1/6`$. But (2) then requires $p=2$, $W=8$, and both neighbors in $J$
have integer part two. Hence $`rv\le R<t/(2+t)<1/9`$.

**Three low entries.** If at most one has integer part one, denote its
error by $x$, taking $x=0$ if absent. Equation (1) gives

```math
K\le3-A(1-E)-2E+E^2/2+x-x^2/2\lt 2,
```

since $A\ge5$, $`E<1`$, and $x-x^2/2\le1/2$. If all three have integer
part one, (2) would require $3\le W\le2$. This leaves $(1,1,2)$. Every
gain is at most one by the strict sum bounds $`y_1+y_2<3`$ and $`y_j+y_3<4`$
for $j=1,2$. Thus all gains equal one and $K=2$.

**Four low entries.** As above, $p=2$ and the two selected neighbors have
integer part two. Each has error at least $h=(1-2t)/(2+t)$ from its edge
with $2+t$. If the fourth member is $1+w$, then $`w<1-t-2h`$ and for
any of the other three entries $2+v$ we have $`w+v<1-t-h`$. Therefore

```math
(1+w)(2+v)\lt (1+w)(3-t-h-w)
\le(2-t-2h)(2+h)=3-\frac{2(1-2t)^2}{(2+t)^2}\lt 3.
```

The middle quadratic increases up to $w=1-t-2h$. This contradicts
reducedness. With four twos, (1) gives $`K\le4-8(1-E)-2E+E^2/2<5/2`$,
so $K=2$. In sorted order $g_{13}\ge1$ because the smallest entry has
two positive neighbors. Thus all gains except possibly $g_{12}$ are
positive. Since $g_{12}\ge0$, $g_{34}$ is largest and the sum of all gains
is six, the stated alternatives follow. This proves the theorem.

## Consequences for the second jump

The two patterns require, respectively,

```math
E\ge U_3(\delta)=2\sqrt{a_2}+\frac{a_3}{\sqrt{a_2}}-4,\qquad
E\ge U_4(\delta)=4\sqrt{a_5}-8 .
```

Indeed, in the first pattern $`S=y_1+y_2\ge2\sqrt{a_2}`$ and
$`y_3 S\ge2a_3`$. The function $S+2a_3/S$ is strictly increasing there
because $`4a_2>2a_3`$. Equality forces
$`(\sqrt{a_2},\sqrt{a_2},a_3/\sqrt{a_2})`$. In the second pattern sum
the two AM–GM bounds on a positive matching. Equality makes both pair
products $a_5$ with all four entries equal to $\sqrt{a_5}$.

Each bound below one is attained. To check the integer parts, $`U_3<1`$
implies $`\delta<1/31`$ and $`a_3^2-a_2^3=1-2\delta^2-\delta^3>0`$,
while $`U_4<1`$ gives $`\delta<1/64`$ and $`a_5-a_2^2=1-\delta^2>0`$.
In both cases the stipulated integer parts are lower bounds and the total
error is below one, so none can be larger. The required edge scores follow
from the displayed coordinates. Any deletions before attaining the smaller
bound must have zero error. For $`c>0`$ only zeros and ones can have zero
error. At $c=0$ restoring an integer $b\ge2$ would add at most
$b-1-C(b)$ to $K$, strictly negative for $b\ge3$. It is also strictly
negative for $b=2$, since every minimizing coordinate has error below
$1/2$. Thus these are all minimizers up to appending zeros and ones.

Finally $`U_3<1`$ is equivalent to $`16\delta^2+31\delta-1<0`$, while
$`U_4<1`$ is equivalent to $`\delta<1/64`$. Hence the second jump exists
exactly for

```math
0\le c\lt \frac{33-5\sqrt{41}}{32}.
```

At $c=1/65$ the three-entry construction works. At the upper endpoint
the three-entry bound equals one and the four-entry bound exceeds one.
