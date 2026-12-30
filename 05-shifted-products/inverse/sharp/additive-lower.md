# Lower bounds for families with a prescribed loss

We prove optimality of the [short tables](../additive.md).
Write $a$ for the allowed loss. A family consists of a fixed
multiset and one or two fixed values with free multiplicities.
Only the sum bound and the score matter. In particular a proposed
competitor need not minimize the sum at its own score.

## 1. Forcing a main value

Use $C(n)=\binom n2$ and $H_d(dR+r)=dC(R)+Rr$ for $0\le r\lt d$.
Choose a squarefree $d$ in $\mathcal D=\{1,2,3,5,6,7\}$ and fix
$r$, a real offset $0\le\delta\lt1$ and an integer $z$. Our tests
require a score of at least
```math
H_d(p)+z,\qquad p=dR+r,\qquad t=(p+\delta)/\sqrt d .             \tag{1}
```
Here $z$ is the **required** increment, after subtracting the
allowance $a$. We exhibit a feasible list scoring at least
$H_d(p)+z+a$. The actual maximum may be higher.

At zero shift use the sum $t$. For the lower bounds as $c\downarrow0$
suppose that too few families suffice along a sequence of positive
shifts. Use all the zero-shift tests, since a fixed list cannot
lose score when the shift increases. In Section 2 we also use
specified lists whose sums move with $c$.

**Pass to limiting families first.** Along a subsequence each
free value and each fixed total has a limit in $[0,\infty]$.
Discard families with divergent fixed total. Sort each remaining
fixed multiset in decreasing order, pad by zeros and pass to
coordinatewise limits. The resulting fixed list may be countable
with bounded sum. A free value tending to zero or infinity can be
dropped. At a fixed bounded sum any entry on a scoring pair is bounded
below away from zero. Only a bounded number of fixed positions can
matter, and every remaining free multiplicity is bounded.
For each test take a further subsequence fixing the family and
the relevant multiplicities. Upper semicontinuity of the floors
and the sum bound give a limiting list satisfying (1). Summable
lists have only finitely many scoring pairs. This argument uses
the same limiting menu for all tests. At zero just use the
original menu.

**Isolate the row.** In all tests
$A_d=\sqrt d/2+\delta/\sqrt d\lt\sqrt2$.
We may choose infinitely many $R$ so that
```math
\sqrt j/2+\{\sqrt j\,t\}/\sqrt j\gt A_d+\epsilon
\qquad(j\ge1,\ j\ne d) .                                      \tag{2}
```
Indeed the phases for $j\in\mathcal D\setminus\{d\}$ have steps
$\sqrt{jd}$, rationally independent together with 1. Take all these
fractional parts near one, from below. This also handles $j=4$
when $d\ne1$, and $j\ge8$ is automatic. At $d=1$ we use $\delta=0$.
The separate test at $t=k+5/6$ in Section 3 allows equality for
$j=4$ expressly. The same phase choices work on either parity of $k$.

Consider a single limiting family serving infinitely many of these
tests. Let $T\le t$ and $B$ be the actual sum and ordinary score.
Along a subsequence the free values accounting for positive limiting
fractions of the sum will be called the main values. We have
```math
\frac{t^2-2B}{2t}
=\frac{t^2-T^2}{2t}+\frac{\sum x_i^2}{2t}
   +\frac{\sum_{i\lt j}\{x_i x_j\}}{t}
\le A_d+O(1/t).                                               \tag{3}
```
In particular $T=t+O(1)$, and the main values carry limiting
fractions summing to one. All products between them, including
squares, are integers. Otherwise (3) would have a term growing
linearly with $t$.

For each main value $b=\sqrt j$ let $n_b$ be its multiplicity
and $Y'$ the entire list outside the main groups. Its fractional
loss to $Y'$ has per-copy sum $\sum_{y\in Y'}\{by\}=O(1)$.
The quantity
```math
W_b=b(t-T)+\sum_{y\in Y'}\{by\}
```
is nonnegative and congruent to $bt$ modulo one. Retaining these
cross terms and the main diagonals in (3) gives the lower bound
$\sum_b (bn_b/t)(b/2+W_b/b)+o(1)$. Thus (2) forces the only main
value to be $\sqrt d$. Also $W_{\sqrt d}=\delta$ eventually, since
it cannot exceed $\delta+o(1)$ and differs by an integer. In particular
```math
\boxed{\sum_i\lfloor\sqrt d\,x_i\rfloor=p,\qquad
       \sum_i\{\sqrt d\,x_i\}\le\delta .}                     \tag{4}
```
Consequently $\sqrt d$ is free and the **fixed** entries have
fractional sum at most $\delta$. At $\delta=0$ the fixed entries
are a finite list of digits $i/\sqrt d$ with positive integer $i$.

## 2. Integer tests and the extra length condition

Take $\delta=0$. Remove all digits $d$ from a limiting list in (4).
Let $m_i$ count each other digit $i$ and put $q=\sum i m_i$.
The tail must satisfy $q\equiv r\bmod d$ and
```math
\begin{aligned}
&\sum_i P(i,m_i)+2\sum_{i\lt j}(ij\bmod d)m_i m_j
      \ \le\ r(r-d)-2dz,\\
&P(i,m)=i(i-d)m+(i^2\bmod d)m(m-1).                         \tag{5}
\end{aligned}
```
This is the expansion of $p^2-dp-2dB$. At $d=1$ it just bounds
$\sum_i i(i-1)m_i$ by $-2z$. For squarefree $d\gt1$ each
$i\lt d$ has $i^2\bmod d\gt0$. All terms with $i\gt d$ are
positive when present. Thus the off-main counts and digits are
bounded for fixed $z$. In particular there are $R+O(1)$ mains.

In a **positive-shift** test $(r,z,l)$ the given feasible list has
digit sum $p$ and length $R+l$. Use the actual sum
$(p-c(R+l))/\sqrt{d-c}$ instead of $t$ by taking entries
$(i-c)/\sqrt{d-c}$ for digits $1\le i\le d$.
These lists keep their ordinary scores for small $c$.
We claim that any limiting tail for the repeated tests satisfies
```math
\sum m_i-(q-r)/d\ge l .                                       \tag{6}
```
Indeed for each fixed $R$ keep the positive limiting entries and
take a subsequence fixing the pair scores. Entries converging to
zero are isolated at such a fixed sum. No edge gains in passing
from the limit to the approximating lists. Since the limiting
score exceeds the required score by $O(1)$ by (5), only $O(1)$
edges incident to mains can lose a point. These bounds may depend
on the test type, independently of $R$.

On the remaining edges to mains we can give each vertex incident
weight $i-c$. First distribute the bounded off-main weights equally
to all available mains. The residual weights on the mains are
$d-c-O(1/R)$ on a clique missing $O(1)$ edges. Every nonempty
independent set has bounded size and $R-O(1)$ neighbors. Thus the
[independent-set criterion](../stability/infinitesimal-integers.md#1-what-may-happen-to-a-demand-graph-at-zero)
fills the residual weights for all large $R$. On weighted edges
the two ratios to $(i-c)/\sqrt{d-c}$ have product at least one.
Weighted AM–GM gives cost at least $(p-cn)/\sqrt{d-c}$ for $n$
retained entries, even if some digits exceed $d$. Thus $n\ge R+l$.

**Five compulsory pairs.** For each $d\gt1$ in $\mathcal D$ take
$U$ arbitrarily large but fixed while $R$ increases. Use
$n$ mains and $U$ unit digits at $p=dn+U$. The required score
is $dC(n)+nU-a$, and the required length is at least $n+U$.
Some limiting family must serve such repeated tests for unbounded
$U$. It already has $\sqrt d$ free. To make $d\,\mathrm{length}-p$
at least $(d-1)U$, its other free value must be $i/\sqrt d$ for
some $i\lt d$ with multiplicity at least $(d-1)U/(d-i)-O(1)$.
The right side of (5) is now $U(U-d)+2da$. For $i\ge2$ the
quadratic coefficient $(i^2\bmod d)(d-1)^2/(d-i)^2$ exceeds one.
So $i=1$.

Moreover the fixed multiset consists only of those two values.
Indeed let its other digits have sum $s$ and count $h$. With
$n-j$ mains the length condition gives $(d-1)j\ge s-h$.
Write $f$ for the sum of $\lfloor i/d\rfloor$ over the other
fixed digits. If any occur then $j\ge f+1$, since
$i-1\gt(d-1)\lfloor i/d\rfloor$ for $i\ge2$, $i\ne d$.
The score is
$dC(n)+nU-jU-dC(j)+f(U+dj-s)+O(1)$ by counting interactions
with the $U+dj-s$ unit digits. This loses at least $U-O(1)$,
contradicting the test for large $U$. We have proved necessity
of the five ordinary pairs in the limit, with no restriction on
the original families. A sixth family is forced by $d=1$, $t=k$
and $z=-a$.

## 3. One free multiplicity at zero

At $\delta=0$ force all $d$ residues in every row of $\mathcal D$,
using the basic pairs. A single free value must be $\sqrt d$ and
the fixed tail determines the residue in (4). Thus at least
$1+2+3+5+6+7=24$ families are required for any fixed loss.

In the [ordinary table](../../../03-unrestricted-dimension/01-minimum-sum/minimum-sum-formula.md)
use the following positive offsets. In each entry the available gain
over $H_d$ exceeds the allowance, whereas the integer maximum at
this residue is $H_d$. Each requires its own additional family,
since the fixed tail must have a nonzero fractional part and
determines the residue.

| Allowance | $d=2$ residues | $d=3$ | $d=5$ |
|---:|:---|:---|:---|
| 2 | 0 | | 2, 4 |
| 1 | 0, 1 | 0 | 1, 2, 3, 4 |

This proves 27 with loss two. With loss one two more families
are needed. First take $t=k+5/6$ on both parities, isolating
the integer rows as in Section 1. The gain is at least two and
we need $C(k)+1$. The only possible free values are 1 and 2.
The constant residue-zero family with integral tail cannot
gain a point. A family with free 2 serves just one parity by
(4) with $p=2k+1,d=4,\delta=2/3$. Hence if only one new
family serves both parities it has free 1 and fixed fractional sum
at most $5/6$. It cannot also attain 212 at $224/\sqrt{105}$
by the [exceptional-sum lemma](near-213.md). Nor can any earlier
family, by that lemma and (4). Thus at least $24+7+2=33$
families are necessary.

## 4. Tests with two free multiplicities

A family serving repeated integer tests of two different labels
would have to use both main values as its free values and have
empty fixed tail, since the digit lattices meet only at zero.
It can then supply only a constant list on each lattice.
We use nonzero residues or require a positive gain at residue
zero to preclude this. Together with row 1 this already proves
the bound six for any fixed loss at zero.

Here is the complete list of positive-offset tests used below.
The last column gives the selected construction in the notation of
[the compact formula](../compact.md#2-one-index-below).
The target increment $z$ is again after the permitted loss.

| Test | Loss | $d$ | $r$ | $\delta$ | $z$ | Construction before allowing loss |
|:---|---:|---:|:---|:---|---:|:---|
| $P_2$ | 1 | 2 | 0 | $6\sqrt{10}-18$ | 2 | six $\sqrt5$ |
| $P_3$ | 1 | 3 | 0 | $7\sqrt2-9$ | 1 | triangle $G$ |
| $P_5$ | 1 | 5 | 2, 3 | $1/2$ | 1 | two reciprocal lows |
| $P_6$ | 1 | 6 | 1 through 5 | $2/5$ | 1 | two reciprocal lows |
| $P_*$ | 2 | 5 | 2 | $4\sqrt{10}-12$ | 1 | four $\sqrt2$ |

A family assigned to the test at $k$ with free main 1 cannot
help at any of these tests. Its fixed entries are ones and at most
$a$ twos by (5), since here $a\le2$. With free values 1 and
$\sqrt j$ the entire off-main part in the other test is integral.
For $j=5$ the fractional sum allows total weight at most two,
giving only a lone one at residue 2 and no possibility at 3.
For $j=3$ and $a=1$, at residue zero only the empty tail or a
single two fits. For $j=6$ even a one is too expensive in fractional
part. At $P_2$ equality in the [ordinary row 2 bound](../../../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/main-value-root-2.md)
forces six $\sqrt5$'s and the rest $\sqrt2$'s.

**Sharing between labels.** In an integer test at $d$ all
nonmain digits form a word $w$. If this family also serves a
positive-offset test at $j\ne d$, both free values are determined.
The fixed nonmain part in row $d$ is exactly $w/\sqrt d$,
since $\sqrt j$ is off the lattice. Thus in row $j$ we need only
try the word $w$ with some extra copies of digit $d$, still divided
by $\sqrt d$. Appending $\sqrt j$'s has no effect on the residue
or the gain. The fractional bound (4) limits the extra copies.
Section 6 checks the few comparisons below by integer arithmetic.

### Loss two

At zero use a test at residue 1 in each of rows 2, 3, 6 and 7
with $z=-2,-2,-1,-1$, respectively. Use both residues 1 and 2
in row 5 at $z=-2$. The first four cannot serve $P_*$ by the
sharing check. If a single family covers both row 5 tests, its
second free value is also on the row 5 lattice. Such a family
cannot serve $P_*$ either, since the integer maximum there is
$H_5$. Together with row 1 this gives at least seven.

For positive shifts start with the six compulsory families of
Section 2. Add a test at $(r,z,l)=(2,-1,3)$ in each of rows
6 and 7. The words `22334` and `22444` with $R-2$ mains
respectively have gain one. The compulsory pairs cannot meet
these tests, since the pair of length $R+2$ is too short and
the preceding pair loses two points from $H_d$. Thus they
require two additional families. Neither can serve $P_*$
by the sharing check. The compulsory pairs cannot do so either,
proving the lower bound nine.

## 5. Loss one with two free multiplicities

The family for $P_2$ is separate in both arguments. Its only
possible lists in the repeated test have six $\sqrt5$'s and the
rest $\sqrt2$'s, by (4) and the row 2 equality case. It cannot
serve an integer test at another label with nonzero residue or
a required positive gain. Nor can it supply residue 1 in row 2.
For any second free main other than $\sqrt5$ the six $\sqrt5$'s
are fixed and their fractional sum rules out $P_3,P_6$. With
second main $\sqrt5$, row 5 allows at most three $\sqrt2$'s
at offset $1/2$. Their possible residues are $0,3,1,4$, and
residue 3 gains nothing. So neither $P_5$ test is served.

**Zero shift.** Besides row 1 and $P_2$, take the following
integer tests.

* Rows 2 and 3 each need a family for $r=1,z=-1$.
* Rows 6 and 7 each need at least two. Use every residue with
  $z=[r=0]$, permitted by the ordinary table. One family could
  vary only one tail digit, and the check in Section 6 excludes
  covering all residues in this way.
* Require residues 1 and 2 at $z=-1$ in row 5. The preceding
  integer tests cannot serve $P_5$ by Section 6. If just one
  family suffices here its free values are both on the lattice,
  so it cannot supply $P_5$. This requires two families in total
  for row 5.

We have ten. Each has a free main and a bound on the fractional
sum of its fixed entries from (4). The [exceptional-sum lemma](near-213.md)
excludes them all at the sum for 213, so an eleventh is necessary.

**Positive shifts.** Start with the six compulsory families. In
addition to $P_2$ apply the following integer tests in rows 6
and 7. The words are witnesses before subtracting one point.
Append mains to the stated index $dR+r$.

| $(r,z,l)$ | Row 6 | Row 7 |
|:---|:---|:---|
| $(0,1,2)$ | `2334` | `2444` |
| $(1,0,3)$ | `22333` | `244444` |
| $(2,-1,4)$ | `2233334` | `3333335` |
| $(3,-1,4)$ | `222333` | `2244444` |
| $(4,-2,5)$ | `22233334` | |

The compulsory pairs either miss the score or are too short.
Section 6 shows that at least two new families are needed in
each row. None of these repeated tests can share a family with
$P_3$ or $P_5$. The row 7 tests also cannot share with $P_6$.
The compulsory pairs cannot achieve a positive gain in
$P_3,P_5,P_6$.

At least two further families are needed for $P_3$ and the two
$P_5$ tests. A family serving both labels would have free
$\sqrt3,\sqrt5$, so it could serve just one residue at $P_5$,
since $\{\sqrt{15}\}\gt1/2$.

We need one more family for the combined requirements. Indeed,
if the row 6 integer tests take at least three families we are
done. Otherwise both row 6 families have to serve multiple
residues, since a single family serves at most three of the five.
Their second free values are therefore both lattice digits.
Section 6 shows that together they miss at least three of the
five $P_6$ residues. Two families for $P_3,P_5$ cannot fill
that gap.

* Sharing $P_3$ with $P_6$ covers at most two $P_6$ residues,
  since $2\{\sqrt{18}\}\gt2/5$.
* Sharing $P_5$ with $P_6$ covers at most one residue of each.
  In row 6 a $\sqrt5$ is excluded by $\{\sqrt{30}\}\gt2/5$.
  In row 5 each $\sqrt6$ contributes 5 to the index, leaving
  the residue unchanged.

Thus if one family serves both $P_5$ residues only the other
family can serve $P_6$, and it must also serve $P_3$. If they
split the two $P_5$ residues, one must serve both $P_3$ and
$P_5$ and has no free slot for $\sqrt6$.

The subtotal is at least $6+1+2+2+2+1=14$. Every family counted
serves a repeated test with the fractional bound (4). The sum
for 213 requires a fifteenth family. This concludes the lower
bounds, since any sequence of smaller covers as $c\downarrow0$
would supply the limiting families just excluded.

## 6. Checking the finite word conditions

For (5) the sums of the separate negative minima in rows
2, 3, 5, 6, 7 are $-1,-4,-24,-46,-96$. Each $P(i,m_i)$
is bounded above by 128 after allowing for all the negative terms.
For $i\ge17$ the first copy already exceeds this. For $m\ge64$
the same holds at every $i\ne d$ by the linear term for $i\gt d$
or the positive quadratic coefficient for $i\lt d$.
The check uses a relaxed fractional bound of $.90$ at $P_3$
and $.65$ at $P_*$. The rational tests are exact.

The dictionary key in `check` fixes the nonvarying digits after
erasing the second free digit. The value zero for that digit
means only the main multiplicity is used. If the other free value
lies off the lattice, it can never be used on these integer
tests and the same zero key applies. Removing fixed copies of a
free value only enlarges the set of lists being tested.

~~~python
from itertools import combinations
from math import isqrt
def tails(d,r,z,l):
 def P(i,m):
  return i*(i-d)*m+(i*i%d)*m*(m-1)
 digits=[i for i in range(1,17) if i!=d]
 B=r*(r-d)-2*d*z
 neg={i:min(P(i,m) for m in range(64)) for i in digits}
 assert B-sum(neg.values())<=128
 def visit(a,w,bound):
  if a==len(digits):
   q=sum(w)
   if q%d==r and (l is None or len(w)-(q-r)//d>=l):yield w
   return
  i=digits[a]
  spare=sum(neg[j] for j in digits[a+1:])
  cross=2*sum(i*j%d for j in w)
  for m in range(64):
   t=bound-P(i,m)-cross*m
   if t>=spare:yield from visit(a+1,w+(i,)*m,t)
 yield from visit(0,(),B)
def foreign(d,w,j,r,b):
 # free main sqrt(j) can be removed, leaving w and t copies of digit d
 assert d!=j
 t=0
 while True:
  u=w+(d,)*t
  q=sum(isqrt(j*i*i//d) for i in u)
  if 10000*j*sum(u)**2>d*(100*q+b)**2:return False
  if q%j==r and sum(x*y//d for x,y in combinations(u,2))>(2*q-j)**2//(8*j):
   return True
  t+=1
def check(d,tests,forbid=()):
 sets={}
 for k,(r,z,l) in enumerate(tests):
  for w in tails(d,r,z,l):
   assert not any(foreign(d,w,*f) for f in forbid)
   for i in {0,*w}:
    key=i,tuple(j for j in w if j!=i)
    sets.setdefault(key,set()).add(k)
 return list(sets.values())
p3=[(3,0,90)]
p5=[(5,2,50),(5,3,50)]
p6=[(6,r,40) for r in range(1,6)]
star=[(5,2,65)]
for d in (2,3,6,7):
 check(d,[(1,-2+(d>=6),None)],star)
 check(d,[(1,-1,None)],p5)
for d in (6,7):
 zero=[(r,int(r==0),None) for r in range(d)]
 assert max(map(len,check(d,zero,p5)))<d
 check(d,[(2,-1,3)],star)
 pos=[(0,1,2),(1,0,3),(2,-1,4),(3,-1,4)]
 if d==7:
  assert max(map(len,check(7,pos,p3+p5+p6)))<4
 else:
  pos.append((4,-2,5))
  v=check(6,pos,p3+p5)
  assert max(map(len,v))<=3
  v=check(6,pos+[(r,1,None) for r in range(1,6)])
  for s,t in combinations(v,2):
   if set(range(5))<=s|t:
    assert len(s|t)<=7
print('ok')
~~~
