# How many families do the last three points require?

For a shift $0\le c\lt1$ and a sum bound $t$ let
```math
F_c(t)=\max_{\sum x_i\le t}\sum_{i\lt j}\lfloor x_i x_j+c\rfloor .
```
The lists are finite, nonnegative and of arbitrary length.
A family has a fixed finite multiset $Y$ and either one or two
fixed positive values with freely varying multiplicities. For example,
with two free multiplicities its members are
$Y\cup u^{[n]}\cup v^{[m]}$ for all nonnegative integers $n,m$.
The numbers and $Y$ may depend on $c$.

Fix an integer loss allowance $a\ge0$. Write $R_j(c,a)$ for the
fewest families with $j$ free multiplicities that attain at least
$F_c(t)-a$ within **every** sum bound $t$. The empty list is always
available. Equivalently at each threshold $S_c(M)$ we must attain
at least $M-a$. In particular $R_j(c,0)$ is the usual exact count.

**Theorem.** In the last column $a\ge3$ is any fixed integer.

| Free multiplicities and shift | Exact | Loss 1 | Loss 2 | Loss $a\ge3$ |
|:---|---:|---:|---:|---:|
| One, $c=0$ | 53 | **33** | **27** | **24** |
| Two, $c=0$ | 19 | **11** | **7** | **6** |
| Two, all sufficiently small $c\gt0$ | 36 | **15** | **9** | **6** |

The last line is also the **sharp uniform bound** over all positive
shifts. For one free multiplicity and a positive shift, the leading
constants as $c\downarrow0$ are

| Limit | Exact | Loss 1 | Loss 2 | Loss $a\ge3$ |
|:---|---:|---:|---:|---:|
| $\lim\sqrt c\,R_1(c,a)$ | 8.267677 | **6.170363** | **5.027964** | **5.027964** |

Decimals are rounded. See [the limit formula](scaling/additive-families.md)
for the exact constants and the transition when $a$ grows with $1/c$.
For example the same leading constant holds for losses 2 and 100,
and even for growing losses $2\le a=o(1/\sqrt c)$.
When $ca$ has a positive limit use the [fixed-size law](scaling/fixed-size.md)
and its [explicit inverse](scaling/family-staircase.md).

The exact columns were obtained in the [ordinary](zero-shift.md),
[positive-shift](closure.md) and [one-multiplicity](plusone/family-count.md)
counts. Below we construct the smaller covers. The
[lower bounds](sharp/additive-lower.md) allow arbitrary real entries,
including families outside these tables. The only small sum needed
there is [the sum for 213](sharp/near-213.md).

## 1. Six, nine and fifteen families at positive shifts

Write $s_i=\sqrt{i-c}$, $u_{d,i}=(i-c)/s_d$, $v_d=u_{d,d-1}$ and
$w_d=(1-c)/v_d$. In a row with main value $s_d$ the word `23`
means one copy of $u_{d,2}$ and one of $u_{d,3}$. The other numbers
in a word are read in the same way.

**Loss three.** Take the [six pairs](six-pairs.md). In the first
pair allow $s_1,s_2$ as free values, so the constant list remains
available. The other five pairs have free values $s_d,u_{d,1}$
for $d=2,3,5,6,7$.

**Loss two.** Add these three families.

| Free values | Fixed entries |
|:---|:---|
| $s_2,s_5$ | None |
| $s_6,u_{6,1}$ | `23` |
| $s_7,u_{7,1}$ | `24` |

**Loss one.** Keep all nine and add six more.

| Free values | Fixed entries |
|:---|:---|
| $s_6,u_{6,1}$ | `223` |
| $s_7,u_{7,1}$ | `224` |
| $s_d,v_d$ for $d=3,5,6$ | One $w_d$ per family |
| Unused | The [213-point list](all-targets.md#1-the-formula-for-m66) |

Unused multiplicities may be set to zero. We verify the tables at
the exact minimum for each score using the [all-target formula](all-targets.md).

### Integer entries

At index $p$ put $C(n)=n(n-1)/2$,
$D(R,U)=dC(R)+RU$ for $p=dR+U$, and
$H_d(p)=D(R,p\bmod d)$ with $R=\lfloor p/d\rfloor$.
A pair of $R$ mains and $U$ unit digits scores $D(R,U)$.
Replacing some ones by a word of equal digit sum gains the score
inside the word and loses $\sum(i-1)$ units of length. At a fixed
index greater length means lower cost.

For $d=2,3$ a pair suffices exactly. For $d=5$ the
[integer calculation](by-length.md#5-a-shortcut-for-the-19-integer-families)
gives a pair within one point, since the maximum gain at the
preceding pair is one. For $d=6,7$ the two words just listed give
the following gains.

| Gain | Row 6 | Row 7 | Length lost |
|---:|:---|:---|---:|
| 1 | `23` | `24` | $d-3$ |
| 2 | `223` | `224` | $d-2$ |

Here is a direct check of the available length. When $M\le H_d(p)$
take the largest $U$ with $D(R,U)\ge M$. If the winning length
exceeds $R+U$, put $g=M-D(R-1,U+d)$. By the
[length rule](compact.md#1-six-ordinary-prices) we have $g\le3$.
At $g=1$ the preceding pair already suffices within one point.
At $g=2,3$ the required lengths are at most $R+U+2,R+U+1$,
respectively. In the preceding pair replace ones by the word of
gain $g-1$. The length is exactly that upper bound. For loss two
only the gain-one word at $g=3$ is needed.

When $M\gt H_d(p)$ put $p=dR+r$, $0\le r\lt d$.
At $r\ge3$ the pair $R,r$ suffices within one point.
For $r=0,1,2$ the following table gives the largest required
score and length at that score. Use the pair $R-1,r+d$ and
the indicated word. For $r=0$ and the smaller gain one the
pair alone suffices.

| $r$ | $M-H_d(p)$ | Length | Word gain needed for loss one |
|---:|---:|---:|---:|
| 0 | 2 | $R+2$ | 1 |
| 1 | 1 | $R+3$ | 1 |
| 2 | 1 | $R+3$ | 2 |

All words fit, including at 38, the only small target requiring
one of these checks.

### Other entries

In the [correction rules](compact.md#2-one-index-below) we may use
the pair at the same index for a gain of one. At a reciprocal gain
of two in row 5 or 6 take the one-point reciprocal with one fewer
high and one fewer low. The cost decreases since
$(1-c)/(d-1-c)-c\gt0$ through $c=1/8$.
For the triangle $G$ in row 3 use the one-point
[reciprocal replacement](../forward/few-values.md#other-lists).
In all three cases the pair without the word suffices for loss two.

A mixed choice either uses $s_2,s_5$ alone or comes from
replacing $s_5$ by $s_2,u_{5,2}$. Undoing the exchange saves sum
and loses one point. The selected cases above 66 have
nonnegative counts before the exchange.

Suppose $M=C(k)+j$. For $j=1$ the $k$ copies of $s_1$ suffice.
For a stable second gain or a row 4 second gain use
$k-2$ copies of $s_1$ and two of $s_2$, scoring $C(k)+1$.
In normalized units $V_i=s_i/s_1$ this costs $k-2+2V_2$.
The stable choices exceed this since
$u_{2,3}\ge2s_1$ and $4V_5-8\ge4\sqrt5-8\gt 2V_2-2$
in the required range $c\le1/8$. For row 4 put $p=2k+1$,
$k\ge12$. The normalized cost is at least
```math
\frac{2k+5/3-c(k/2+15/4)}{2-5c/4}
\ \ge\ k+5/6+c\ \gt\ k-2+2V_2 .
```
Indeed in the reciprocal formula use $\lfloor p/4\rfloor+1\le k/2+5/4$,
$2(1-c)/(3-c)\ge2/3-c/2$ and the tangent upper bound on
$\sqrt{(4-c)(1-c)}$.

The [small tables](sharp/small-families.md) leave only the following
checks. For 2, 7 and 11 use the preceding triangular score.
At 8, $c\le.076$ and $2V_3+2/V_3\lt\sqrt{24}$ gives seven points.
At 17, $c\le1/13$ and $4+2V_2\lt\sqrt{48}$ gives sixteen.
The right sides are the respective normalized costs at zero and
the costs increase. At 31 use the cheaper
[30-point pair](plusone/early-jumps.md). For 37 the preceding
triangular score suffices, and for 58 the same-index pair gives 57.
At 213 use the last family for loss one. For loss two use
$19+2V_2\lt224/\sqrt{105}$ since the triangle wins only below $1/80$.

## 2. Saving families at zero shift

For loss two keep the six initial families and the mixed pair
$\sqrt2,\sqrt5$. The integer bonuses over $H_d(p)$ at zero are
at most two. The mixed pair and the first family cover the remaining
three-point cases by Section 1.

For loss one use the following eleven families. Each option in the
last column is a single fixed multiset. Digits in rows 6 and 7
are divided by $\sqrt d$.

| Free values | Fixed entries |
|:---|:---|
| $1,\sqrt2$ | None |
| $\sqrt2,\sqrt5$ | None |
| $\sqrt2,\sqrt3$ | $1/\sqrt2$ |
| $\sqrt3,1/\sqrt3$ | None |
| $\sqrt5,1/\sqrt5$ | None |
| $\sqrt5,4/\sqrt5$ | $\sqrt5/4$ |
| $\sqrt6,2/\sqrt6$ | `334` |
| $\sqrt6,4/\sqrt6$ | `2333` |
| $\sqrt7,4/\sqrt7$ | `2` or `22` |
| Unused | The 213-point list |

The third family does two jobs. At an odd row 2 index, append
$\sqrt2$'s to the fixed entry. At the row 3 correction of gain two
use just one $\sqrt2$ and append $\sqrt3$'s. The pair
$\sqrt2,1/\sqrt2$ has index 3 in row 3, gains one and has offset
$3\sqrt{3/2}-3\lt7\sqrt2-9$. Even row 2 indices are already
covered by the second family.

The four row 6 and 7 families attain all the necessary integer
maxima by the [ordinary table](zero-shift.md#1-a-cover-with-19-families).
This also deals with the gain two of a row 6 positive offset,
since the integer maximum gains at least one. The other
replacements are the ones in Section 1 at zero. Equivalently take
the positive-shift estimates to zero at each fixed target. Only
finitely many count choices occur for each target.

## 3. One free multiplicity at zero

With loss at least three use one family per residue of each
$d=1,2,3,5,6,7$, giving 24 in total. At $p=dn+r$ take $n$
copies of $\sqrt d$ and $r$ entries $1/\sqrt d$.

For loss two add three families. One has main $\sqrt2$ and two
fixed ones. This gives gain one at even index with offset
$2\sqrt2-2\lt6\sqrt{10}-18$. With fourteen mains it also gives
211 at sum $14\sqrt2+2\lt224/\sqrt{105}$. The other two have
main $\sqrt5$, one low $\sqrt5/4$ and four or two highs $4/\sqrt5$,
giving gain one at residues 2 and 4. These are all the required
increments in the [ordinary table of offsets](../../03-unrestricted-dimension/01-minimum-sum/minimum-sum-formula.md).

For loss one change the initial 24 tails as follows. Use `23` at
residue zero in row 5 and the [integer words](zero-shift.md#1-a-cover-with-19-families)
at every residue of rows 6 and 7. Add the following nine families.

| Main | Residue | Fixed entries | Gain |
|---:|:---|:---|---:|
| $1$ | 0 | two $\sqrt2$ | 1 |
| $\sqrt2$ | 0 | six $\sqrt5$ | 3 |
| $\sqrt2$ | 1 | five $\sqrt5$ | 1 |
| $\sqrt3$ | 0 | four $2/\sqrt3$ and one $\sqrt3/2$ | 1 |
| $\sqrt5$ | 1 | five $4/\sqrt5$ and one $\sqrt5/4$ | 1 |
| $\sqrt5$ | 2 | five $4/\sqrt5$ and two $\sqrt5/4$ | 2 |
| $\sqrt5$ | 3 | three $4/\sqrt5$ and one $\sqrt5/4$ | 1 |
| $\sqrt5$ | 4 | three $\sqrt2$ | 2 |
| Unused | | the 213-point list | |

For $M\gt381$ the tables verify coverage directly. The chosen
offset at each residue is no larger than the first offset at
which the extra points are needed. All fixed words fit, since
the sum of every selected tail is below 28 and the triangular
bound gives $S_0(M)\gt28$ for $M\gt C(28)$. The elementary check below covers the
initial targets, including tail-size restrictions. Run it in the
directory of [compact.py](compact.py).

~~~python
from compact import C, solve
from inverse import compare
from fractions import Fraction as Q
from itertools import combinations
H=lambda d,p:(2*p-d)**2//(8*d)
def pure(d,word):
 q=sum(map(int,word))
 return (d,q,Q(0),sum(int(i)*int(j)//d for i,j in combinations(word,2))-H(d,q))
def choices(L):
 for d in (1,2,3,5,6,7):
  for r in range(d):
   w='1'*r
   if L==1:
    if (d,r)==(5,0):w='23'
    if d==6:w='2334 233344 22334 23334 334 2333'.split()[r]
    if d==7:w='2444 224 22444 244 24444 2244 24'.split()[r]
   p=pure(d,w)
   assert p[1]%d==r
   yield p
 # (d,index at n=0, cost of tail at n=0 as rational squared, bonus)
 # zero in the third field means that the digit cost p/sqrt(d) applies
 if L==2:
  yield 2,2,4,1
  yield 5,17,Q((17*4+1)**2,80),1
  yield 5,9,Q((9*4+1)**2,80),1
 if L==1:
  yield 1,2,8,1
  yield 2,18,180,3
  yield 2,15,125,1
  yield 3,9,Q(19**2,12),1
  yield 5,21,Q(85**2,80),1
  yield 5,22,Q(45**2,20),2
  yield 5,13,Q(53**2,80),1
  yield 5,9,18,2
  yield 1,213,Q(224**2,105),0
def feasible(M,L,rows):
 cost=solve(M).cost
 N=M-L
 if N<=0:return True
 for d,p,t,z in rows:
  if p==213:
   if N<=213 and compare((Q(t),Q(0)),cost)<=0:return True
   continue
  n=0
  while H(d,p+d*n)+z<N:n+=1
  price=(Q(d*n*n),Q(t)) if t else (Q((p+d*n)**2,d),Q(0))
  if compare(price,cost)<=0:return True
 return False
for L in (1,2,3):
 rows=list(choices(L))
 assert len(rows)==(0,33,27,24)[L]
 assert all(feasible(M,L,rows) for M in range(1,382))
~~~
