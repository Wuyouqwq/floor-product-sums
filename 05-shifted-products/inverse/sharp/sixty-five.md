# Thirteen families are forced at shift one sixty-fifth

Use normalized coordinates at $c=1/65$. Put
```math
f(v)=\left\lfloor\frac{64v+1}{65}\right\rfloor,\qquad
a_i=\frac{65i-1}{64},\quad Q_i=\sqrt{a_i},\quad
h_i=a_{i-1}/Q_i,\quad C(k)=\binom k2 .
```
Write $a=a_2$, $b=a_3$, $s=Q_2$, $`p_5=Q_5=9/4`$.
A [family](two-multiplicities.md) has a fixed multiset and two
independently varying nonnegative integer multiplicities.

**Results.**

* Unconditionally $R_2(1/65)\ge13$ for the actual optimization problem.
  In particular target 212 has the unique minimum list
  $`Q_4^{[8]},h_4^{[3]},(1/h_4)^{[2]}`$.
* For the [candidate rule](one-table.md#1-candidate-rule) the exact count
  is **13**, including all budgets. Starting with the [fixed thirty](two-multiplicities.md#1-a-cover)
  the minimum number of additions for this rule is **six**.
* The proof of necessity uses only a feasible construction at 381.
  The [independent proof for 381](../nearcritical/at381.md) now
  establishes optimality and uniqueness there as well. By the
  [all-target formula](../all-targets.md), the candidate rule is
  complete, so $R_2(1/65)=13$. The same count holds on the
  [entire interval between two crossings](thirteen-range.md).

## 1. The families and the two further tests

The [initial and stable count](intermediate-families.md) is eleven.
Use the following families, specifying a fixed part after a semicolon.

1. $(1,s)$ and $`(1,s\,;\ b/s)`$ for the baseline and stable jumps.
2. The three reciprocal pairs with larger entries $`\sqrt2,Q_2,Q_3`$.
3. The four [asymmetric families](small-families.md) for $8,11,17,31$.
4. $`(Q_i,h_i\,;\ 1/h_i)`$ for $i=4,3$, needed at 37 and 58.

For the candidate rule only two more families are required.

| Target | Additional family | Selected list | Normalized price |
|---:|---|---|---|
| 212 | $`(Q_4,h_4\,;\ (1/h_4)^{[2]})`$ | $`Q_4^{[8]}, h_4^{[3]},(1/h_4)^{[2]}`$ | $`8Q_4+3h_4+2/h_4<21.941240`$ |
| 381 | $`(s,p_5\,;\ a/p_5)`$ | $`s^{[15]},p_5^{[3]},a/p_5`$ | $`15\sqrt{129}/8+367/48<28.941740`$ |

Both lists score exactly their targets by substitution. Both families
are already in the fixed thirty, so the six additions for the initial
and stable range suffice for the candidate rule. The first eleven
families above give a cover from scratch of that earlier range.
For the count of additions, the two stable jumps can share the
additional family $`(1,b/s\,;\ s,s)`$ since the fixed thirty supply
the baseline.

**Verification of the candidate upper bound.** The
[final strip](../last-strip.md) applies for $k\ge200$. For
$12\le k\le199$ the [inverse query](../inverse.py) uses the two
integer indices, fixed tails, stable offers and the extra list at
213. The [two-index proof](one-table.md#2-two-index-choices-really-suffice)
justifies this search over the candidate class. At a target $M$ let
$e$ be the largest score of a least-price candidate. One list attaining
$e$ supplies every target from $M$ to $e$ by monotonicity. Restricting
to those lists also handles ties of different scores. The code below
prints `853 [212, 381]`. Both misses are single-target intervals,
each with just the indicated vector in the candidate search. Only six
of the first eleven families are needed in this check.

Run the Python blocks from the directory containing `inverse.py`,
with assertions enabled. The proof-status flags of the candidate
queries are unused.

~~~python
from fractions import Fraction as F
from inverse import tie_lists,score,triangular as C

c = F(1,65)
a,b,g,p = (F(65*i-1,64) for i in (2,3,4,5))
base = [({F(1),a},{}), ({F(1),a},{b*b/a:1}),
        ({a,1/a},{}), ({b,1/b},{}),
        ({b,a*a/b},{b/(a*a):1}), ({g,b*b/g},{g/(b*b):1})]
extra = {212:{g:8,b*b/g:3,g/(b*b):2}, 381:{a:15,p:3,a*a/p:1}}

def covers(v,free,fixed):
    return (all(dict(v).get(x,0)>=n for x,n in fixed.items()) and
            all(x in free or fixed.get(x,0)==n for x,n in v))

count,miss = 0,[]
for k in range(12,200):
    M = C(k)+1
    while M <= C(k+1):
        _,vs = tie_lists(M,c)
        end = max(score(c,v) for v in vs)
        assert M <= end <= C(k+1)
        if not any(score(c,v)==end and covers(v,*family)
                   for v in vs for family in base):
            assert M==end and len(vs)==1 and dict(vs[0])==extra[M]
            miss.append(M)
        M = end+1
        count += 1
print(count,miss)
~~~

## 2. A certificate for the true minimum at 212

Take any minimum-sum list for score at least 212. Its sum is
below $21.941240$. Remove zeros and $m$ ones and call the remainder
$Y$. Put $p=21-m$, $A=\sum_{y\in Y}f(y)$ and let $Y$ score
$C(p)+g$. Then
```math
A\le p,\qquad g-m(p-A)\ge2 .
```
Equality $A=p$ would let us append 300 ones to $Y$ without changing
its gain. This contradicts the [stable formula](../stable-formula.md),
whose second jump is at offset $`2s+b/s-4>0.974`$.
Thus $g\ge 2+m=23-p$. By [sampling](../finite-method.md), $g\le p$,
so $12\le p\le21$.

Write $h$ for the number of highs $`x_i>1`$ in $Y$, $h+r$ for
their sum, $S$ for the sum of the lows and $n=p+1-h$.
We have $2\le h\le p$ and a high pair scores at least two.
One high would allow at most $(p+1)^2/4$ points. With at least
two highs any two-point cross edge forces a two-point high pair,
and the [binary bound](../nearcritical/all-budgets.md#the-binary-bound)
excludes all scores at most one per pair.
As in the [finite-window proof](../nearcritical/finite-window.md),
nonnegative weights on tight edges sum to each coordinate. We keep
the weights incident to removed ones.

### Integer interval check

Use [Thirteen.cs](../nearcritical/Thirteen.cs) with the changes
below, all made in memory. We give the bounds to specify the exact
test independently of the interval for which that file was written.
Set $D=32768$, $`\tau=1925/D<1-0.941240`$, $j=23-p$. Then
```math
r+S\lt n-\tau,\qquad r\ge2s-2,\qquad r\gt 65(h-n)/128.
```
The last inequality is the tight-edge estimate
$2r\ge(1-1/a)(h+r-S)$.
Let $`w_{ij}=f(x_ix_j)-1`$, $`W=\sum_{i<j}w_{ij}`$.
The cross score is at most $(h+r)S$, giving
```math
j\lt h(1-r)+nr-r^2-C(n-1)+W-\tau(h+r).
```
Write
```math
\begin{aligned}
A_0&=130h-64(h-1),\\
B_0&=2h(65(n-h)+64(h-1)),\\
F_0&=130h(h-j-C(n-1))+1,\qquad P(r)=F_0+B_0r-A_0r^2 .
\end{aligned}
```
Expanding $`\sum_{i<j}(x_ix_j-1)`$ and completing the variance gives
```math
P(r)\gt 130h\tau(h+r)+64\sum_{i\lt j}(x_i-x_j)^2
   +2h\sum_{i\lt j}\big[64(x_ix_j-1)-65w_{ij}\big].
```
The extra unit in $F_0$ enlarges the search. First use the roots of
$P$ to bound $r$. In each ordered box $`L_i\le D(x_i-1)<R_i`$ use
lower bounds on $r$, separations and pair losses on the right. In
each loss use the pair's upper score and clip the loss below at
zero. The maximum on the left is rounded up as in the
[moderate-shift calculation](../nearcritical/moderate-shifts.md).

The suffix and partner tests in that calculation use threshold
$129/64$. A tight high pair of extra score $w$ has product
$1+65w/64$. The cross cap maximizes $q(p+1-\tau-q)$ over total
high mass $q$ above its lower bound. The dynamic program uses
the increasing prices $a_i/u$ below one against each high upper
bound $u$, rounded down. The summed high-pair excess test uses
$2\sqrt{1+65w/64}-2$ and the available mass $n-\tau$ above the
$h$ base units. The [same enumeration](../nearcritical/moderate-shifts.md)
then covers every ordered high score array and every chain of low
rows below these bounds. Every low has a scoring high neighbor.
The thresholds on box width only decide when to enumerate the
remaining possibilities directly.

The final cost test allocates $10^6$ units per vertex as in the
[record certificates](../nearcritical/moderate-shifts.md#certifying-the-records).
An edge requiring product $z/64^2$ receiving $u,v$ units contributes
at most $\lfloor 2\sqrt{zuv}/64\rfloor$ certified units of lower
bound, with the square inequality checked in integers. Unused high
units contribute one each. Reject when the lower bound exceeds
$p+0.941240$. For $`m>0`$ we also have $`h\le A<p`$ and
```math
A-h\ge z_*=\max(0,p-h-\lfloor(g-2)/m\rfloor).
```
Trim the nonincreasing extras $f(x_i)-1$ to a partition of $`z_*`$.
Each part $u$ requires $x_i\ge1+65u/64$, recorded as a loop with
product bound $(1+65u/64)^2$. Test every partition. This accounts
for the removed ones even if they have no extras.

The following PowerShell 7 block uses the source with constants
$20,19$ for the original left endpoint. It checks $9\le p\le21$,
including three redundant rows. The output columns after the row
number count boxes, distinct records within the jobs, survivors
and two unused counters. The totals for the first three are
**52,132,285 boxes, 141,990 records and one survivor**.
An unexpected survivor raises an exception.

~~~powershell
$source = Get-Content -LiteralPath nearcritical/Thirteen.cs -Raw
$cut = $source.IndexOf('if (Lower(size,edges,20,19)>')
$tail = $source.IndexOf('    long Lower(', $cut)
if ($cut -lt 0 -or $tail -lt 0) { throw 'Source layout changed' }
$head = $source.Substring(0,$cut)
$head = $head.Replace('goal=Math.Max(1,13-p);','goal=23-p;')
$head = $head.Replace('40*h','130*h').Replace('20*(n-h)','65*(n-h)')
$head = $head.Replace('20*(h-n)*D,38','65*(h-n)*D,128')
$head = $head.Replace('19','64').Replace('39*D','129*D')
$head = $head.Replace('20*w','65*w').Replace('20*D','65*D').Replace('20*m','65*m')
$head = $head.Replace('7*z<=8*w*D2','64*z<=65*w*D2')
$head = $head.Replace('const long D=32768,','const long T=1925, D=32768,')
$head = $head.Replace('budget=n*D-r','budget=n*D-r-T')
$head = $head.Replace('mass+tail>(p+1)*D','mass+tail>(p+1)*D-T')
$head = $head.Replace('B*x*D-A*x*x+A;', 'B*x*D-A*x*x+A-130*h*T*(h*D+r);')
$head = $head.Replace('Math.Max(r,(n-h)*D/2)','Math.Max(r,((n-h)*D-T)/2)')
$head = $head.Replace('q*((p+1)*D-q)','q*((p+1)*D-T-q)')
$head = $head.Replace('(h-1)*n*D','(h-1)*(n*D-T)')
$head = $head.Replace('spare<=3 && width<=D/12','spare<=1 && width<=D/35')
$head = $head.Replace('spare<=6 && width<=D/24','spare<=3 && width<=D/60')
$check = @'
if (Lower(size,edges,65,64)>p*P+941240) return;
        int m=21-p;
        if (m>0 && h>=p) return;
        int z=m==0 ? 0 : Math.Max(0,p-h-(gain-2)/m);
        void Partition(int i,int t,int cap) {
            if (t==0) {
                if (Lower(size,edges,65,64)>p*P+941240) return;
                if (p!=21 || h!=11 || gain!=2 || size!=13 || edges.Count!=77 ||
                    edges.Any(e=>e.w!=(e.j>=11 ? 0 : e.j<8 ? 3 : e.i<8 ? 2 : 1)))
                    throw new Exception("Unexpected survivor");
                ++remaining;
                return;
            }
            if (i==h) return;
            for(int u=1;u<=Math.Min(cap,t);++u) {
                edges.Add(new Edge(i,i,u));
                Partition(i+1,t-u,u);
                edges.RemoveAt(edges.Count-1);
            }
        }
        Partition(0,z,z);
    }
    int remaining,matched=0,intervals=0;
'@
$code = $head + $check + $source.Substring($tail)
Add-Type -TypeDefinition $code -CompilerOptions @('/optimize','/checked')
[Thirteen]::Check(9,21,3)
~~~

### Equality in the surviving record

There are eight large entries, three middle entries and two lows.
The demands within the first two groups are four and two, between
these groups three, and from either group to each low one.
The displayed list for 212 realizes them. Let $X=8Q_4$, $Y=3h_4$,
$Z=2/h_4$. Place total weight $Z$ between middles and lows,
$Y-Z$ between large and middle entries and $(X-Y+Z)/2$ within
the large group. Distribute each total uniformly on those tight
edges. The weights are positive and incident weights sum to the
displayed coordinate at each vertex. For any competing realization
let $u_i$ be its ratio to that coordinate. On the weighted edges
$`u_iu_j\ge1`$, so $`u_i+u_j\ge2`$ with equality only at $`u_i=u_j=1`$.
Summing proves the minimum and uniqueness.

## 3. A lower bound without solving target 381

Two lists from the same family differ in multiplicity at at most
two positive values. Use the unique minimum lists at the following
twelve tests.

* Take [300 ones](../stability/infinitesimal-one.md) for $C(300)$ and
  the [stable second jump](../tailopt/stable-components.md) at
  $C(300)+2$, with 296 ones, two $s$ and one $b/s$.
* Take the [small tests](small-families.md#2-forced-lists) at
  $2,4,7,8,11,17,31$ and the [next two](intermediate-families.md)
  at 37 and 58.
* Use §2 for 212.

Their multiplicities differ pairwise at three or more values.
We show that **any** minimum list for 381 differs from every test
at three or more values. Its sum is below $U=28.941740$ and it has
no isolated positive vertex. The same argument applies to the
candidate list in §1 since it also has no isolate.

Fix a test list. At most two values can have changed counts if
the new list is in that same family. Count a new value as a
change from zero. Each new multiplicity is at most
$R=\lfloor U^2/4\rfloor$. In fact a value $x\ge1$ has at most
$U$ copies. For $`x<1`$, $m$ copies require a distinct neighbor
of size at least $1/x$, so $U\ge mx+1/x\ge2\sqrt m$.

Use integer units of $1/D$, $D=10^7$, for the following upper
bounds. The dictionary keys are exact squared coordinates. Round
down the costs of retained values and round their sizes up for
scoring. The code checks three possibilities.

1. Change counts at two old values. For each first count maximize
   the second subject to the rounded budget.
2. Change one old count and insert one new value. For each count
   pair use the greatest affordable new value, rounded up. This also
   covers changing only one old count by allowing a zero new entry.
3. Keep all old counts and insert two new values $x\le y$, with
   counts $n,m$. For remaining budget $w$ in integer units,
   $Dx\le w/(n+m)$. On $l\le Dx\le q$ one has $Dy\le(w-nl)/m$.
   Use both upper endpoints for scoring and bisect if necessary.

Inserting a single value is included by zero padding. Every unchanged
test list already fails the budget or the score requirement.
The calculation visits **484,990** intervals in the last case and
all bounds close strictly below 381.

~~~python
from fractions import Fraction as F
from itertools import combinations
from math import isqrt

D = 10**7
S = 289417400
R = S*S//(4*D*D)
a,b,g = (F(65*i-1,64) for i in (2,3,4))
tests = [{F(1):300}, {F(2):1,F(1,2):2}, {a:2,1/a:1}, {b:2,1/b:2},
         {g:3,b*b/g:2,g/(b*b):1}, {b:5,a*a/b:2,b/(a*a):1},
         {F(1):296,a:2,b*b/a:1}, {g:8,b*b/g:3,g/(b*b):2}]
for i,j,t in [(1,2,1),(1,2,2),(1,3,2),(2,4,1)]:
    u = (i*a+t)/j
    tests.append({a*a/u:i,u:j,1/u:t})
for v,w in combinations(tests,2):
    assert sum(v.get(x,0)!=w.get(x,0) for x in set(v)|set(w)) >= 3

def C(n):
    return n*(n-1)//2

def f(z):
    return (64*z+D*D)//(65*D*D)

def check(v):
    L = {x:isqrt(D*D*x.numerator//x.denominator) for x in v}
    U = {x:L[x]+1 for x in v}
    def remainder(*removed):
        V = {x:n for x,n in v.items() if x not in removed}
        w = S-sum(L[x]*n for x,n in V.items())
        z = sum(C(n)*f(U[x]**2) for x,n in V.items())
        z += sum(V[x]*V[y]*f(U[x]*U[y]) for x,y in combinations(V,2))
        def bound(n,m,q,r):
            return (z+sum(j*(n*f(U[x]*q)+m*f(U[x]*r)) for x,j in V.items())
                    +C(n)*f(q*q)+C(m)*f(r*r)+n*m*f(q*r))
        return w,bound
    for x,y in combinations(v,2):
        w,bound = remainder(x,y)
        for n in range(w//L[x]+1):
            m = (w-n*L[x])//L[y]
            assert bound(n,m,U[x],U[y]) < 381
    for x in v:
        w,bound = remainder(x)
        for n in range(w//L[x]+1):
            for m in range(1,R+1):
                assert bound(n,m,U[x],(w-n*L[x]+m-1)//m) < 381
    w,bound = remainder()
    boxes = 0
    if w > 0:
        for n in range(1,R+1):
            for m in range(1,R+1):
                stack = [(0,(w+n+m-1)//(n+m))]
                while stack:
                    lo,q = stack.pop()
                    boxes += 1
                    r = (w-n*lo+m-1)//m
                    if bound(n,m,q,r) >= 381:
                        mid = (lo+q)//2
                        assert lo < mid < q
                        stack.extend([(lo,mid),(mid,q)])
    return boxes

print(sum(map(check, tests)))
~~~

Therefore no twelve families can serve all thirteen tests, even
if a cheaper construction at 381 exists. This proves the true lower
bound and, together with §1 and the all-target formula, the exact
count for the unrestricted problem.
