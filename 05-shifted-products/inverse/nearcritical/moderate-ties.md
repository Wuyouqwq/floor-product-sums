# All moderate-shift ties from row 12 onward in the finite window

Use [the moderate-shift table](moderate-shifts.md), in normalized units.
Write $C(k)=\binom k2$, $`C(k)<M\le C(k+1)`$ and $s=\sqrt{a_2}$.

**Theorem.** For $k\ge12$, $c\ge1/8$ and $`ck<6-2\sqrt2`$, form the
following lists, ignoring permutations and zeros.

* Use $k+1$ ones.
* Use $k-2$ ones and two copies of $s$.
* For every tuple $(2,H,t,g)$ in the moderate table at $k$, use $H$
  copies of $s$ and $t$ copies of $1/s$.

Discard lists scoring below $M$. Keep **every** remaining list at the
least sum, including ties at $k+1$. These are exactly all minimizers
for score at least $M$. The proof actually works for $12\le k\le25$
at every $c\ge1/8$. This covers the stated range since $`k<26`$.

**Rational shifts.** Only $c=1/5$ can give a tie. There the common
pair and the $k+1$ ones tie for $M=C(k)+1$. In row 13 the eight highs
and three reciprocals also tie for that target, and they tie with
the fourteen ones at $M=C(13)+2$. Indeed the two reciprocal offers
in the same row could agree only at $s^2=2$. Tying a reciprocal
offer with the pair or the ones forces $s$ rational whenever $s^2$
is rational. In table order from row 12 the discriminants
$(k-2)^2-4(H-2)t$ and $(k+1)^2-4Ht$ are respectively
```math
(20,49,93,57,160,112,176,124),\qquad
(57,100,160,112,245,185,265,201).
```
The two square entries both give $s=3/2$ in the relevant range.

## 1. Open prices and the right-hand endpoints

Fix any minimizer. Its positive pair demands form a finite record.
It minimizes the sum for this record, hence satisfies the tight-edge
multiplier equations by the [finite-window argument](finite-window.md).
If its sum is below $k+1$, necessarily $`c<1/5`$ by that result.

For a nontrivial minimizer at $k+1$, use the
[integer endpoint lemma](../plusone/integer-endpoints.md) to lower the
shift slightly, preserving the demands and decreasing the cost
strictly. This already excludes $`c>1/5`$. For $`1/8<c\le1/5`$ take
a sequence of such smaller shifts, all above $1/8$. At each shift
minimize the sum for the original record. These lists still cost less
than $k+1$ and converge to the original list. Indeed every limit is
feasible at the original shift and must minimize there. Strict
convexity in logarithmic coordinates gives uniqueness for the record.
Pass to a subsequence fixing all comparisons with one, pair scores
and scores against one. For an open price simply use the original
list throughout.

In these open lists remove $m$ ones, leave $Y$ and put $p=k-m$,
$`A=\sum_{y\in Y} f_c(y)`$, with the current shift used throughout.
If the score within $Y$ is $C(p)+g$, the total gain is
$`g-m(p-A)>0`$, with $A\le p$. These are precisely the hypotheses
of the reduction in the moderate-shift proof. Only sum minimality
for the given demands, the open budget and positive gain are used
to reach its certificates. In particular no assumption of maximum
score is needed.

**Stable case $A=p$.** The [stable tail bound](../stable-formula.md)
allows only gain one here. For an open minimizer the common offer is
available, so equality forces exactly the equal pair with ones by the
[first-jump theorem](../plusone/first-jump.md). For an endpoint,
the common offer forces $c=1/5$. To justify equality at that limit,
append 100 further ones to each open list. The gain remains one, and
the list is now optimal by the
[stable component theorem](../tailopt/stable-components.md).
Near $1/5$ from below, among the gain-one rows of its two tables
only the pair has offset below one. All the other lower bounds exceed
one strictly at $1/5$, using $r=1$ in the second table. Thus, apart
from isolates, the graph is a clique with one double edge. A new
one cannot be incident to that edge, since otherwise all 100 would
have such an edge. Every original vertex already has a positive demand.
Removing the appended vertices leaves a $k$-clique with one double
edge. At the limit its endpoints cost at least $2s=3$ and the
remaining clique costs at least $k-2$. Equality forces exactly the
stated pair and ones by pairwise AM–GM.

**Case $`A<p`$.** The removed-ones certificates give $m=0$. For
$k\ge12$ all the price certificates have $d=2$. The matching proof
gives $`s\sum Y\ge\sum V_i\ge H a_2+t`$ for a qualifying offer.
For a sequence take the same offer and ranks along a subsequence.
All inequalities persist in the limit, including the matching
inequality by interpolation. As the offer reaches the target, both
inequalities must be equalities. In the weighted AM–GM proof every
matched pair must have both scaled entries $`s y_i/V_i=1`$, and every
vertex has positive weight. Thus each entry is $V_i/s$. Raising the
first rank would give a label above 2, impossible by the
[oversized-label lemma](label-splitting.md).

With $h$ highs and $\ell$ lows we therefore have
$`h a_2+\ell=H a_2+t`$. The certificate inequality is affine and
nonnegative throughout $15/7\le a_2\le9/4$. Interior equality gives
$h=H,\ell=t$. At an endpoint a nonzero difference of high counts has
magnitude at least four by the denominators. Since $t\le5$, $`h>H`$
is impossible. For $z=H-h\ge4$ the score change from the offer is
```math
z\big((a_2-2)H+1-t-(a_2-1)z\big)
\le z(3-32/7)\lt -4
```
since $H\le12$ and $t\ge1$. This eliminates any positive gain. Hence
the lists coincide at an endpoint as well.

## 2. The left endpoint $c=1/8$, cost $k+1$

Write $G_k$ for the greatest gain from the table at cost **strictly**
below $k+1$. Suppose there is a minimizer other than the $k+1$ ones.
Its gain is at least $1+G_k\ge2$. Remove $m$ ones as above. Then
$\sum Y=p+1$, and $A\le p$ since equality to $p+1$ would require
only ones in the nonempty positive remainder.

If $A=p$, appending 100 ones preserves the gain. The integer endpoint
lemma applied to this enlarged list gives a strict open-budget gain
of at least two at shifts just below $1/8$, contradicting the stable
formula there. Thus $`A<p`$ and
```math
g\ge G_k+1+k-p\ \ge\
J_p:=\min_{\max(12,p)\le l\le25}(G_l+1+l-p).
```
The integer endpoint lemma also lets us decrease the sum of $Y$
strictly, keeping the removed ones fixed and preserving all scores
at a slightly smaller shift. Thus $p\le8$ is impossible by the
[initial rows](small-budgets.md) and [rows 7–8](../plusone/early-jumps.md),
since then $g\ge6$. For $p\ge9$ it also excludes an entirely binary
$Y$ by the [binary bound](all-budgets.md). One high alone gives at
most $`(p+1)^2/4<C(p)+1`$. Therefore the original list has at least
two highs and a high pair scoring at least two, as in the moderate
reduction.

The following closed-budget check at $1/8$ visits **612,162 boxes**
and **2,789 records**, counting by reduced row and high count as in
[the original checker](verify_moderate.py). Just one record in each
of rows $12,13,15,18$ survives the first cost test, none elsewhere.
Each survivor has $g\le G_p$, so would need $`m>0`$. The removed-ones
tests exclude them all, proving the assertion.

### Changes to the verification

Use the same notation for the box bounds as in the moderate proof.

* Require gain $J_p$ in the initial cross demand and quadratic.
  The quadratic may now be zero. After clearing denominators,
  increasing its constant term by one gives a strict necessary test,
  including the version charging edge losses. The lower bounds on
  $r$ remain valid with weak inequalities. Its upper bound $n$ is
  included by using the exclusive grid endpoint $nD+1$.
* Allow equality in the independent suffix mass test and the
  continuous cross-product bound. Increase the integer low budget
  by one to convert strict tests to weak ones, including the
  independent high set without partners. The pairwise excess test
  also permits equality. A possible high tight pair now needs
  $`l_i l_j\le1+8H_{ij}/7`$. Actual high coordinates remain strictly
  below the box upper endpoints, so the discrete high and low
  score caps are unchanged.
* At a leaf the positive counter $j$ now represents gain $J_p+j-1$,
  because the required score was raised by $J_p-1$. The program
  checks this identity on every emitted record. The cost and anchor
  certificates discard records only for a strict lower bound above
  $p+1$. As in the original proof, with $`m>0`$ and largest high
  below $a_2$, one must have $m\ge2$ by the multiplier equations, so
  $g\le2(p-h)$ precludes positive gain. Otherwise the same truncated
  extra demands against ones are necessary.

Run this block with Python 3 in the present directory. It applies the
changes to a copy of the source in memory. Each replacement has a
unique site. Assertions must be enabled.

~~~python
from pathlib import Path
src=Path('verify_moderate.py').read_text(encoding='utf8').split('def main():')[0]
edits=[
    ('def patterns(k, h):','def patterns(k, h, goal):'),
    ('C(k)-C(h)+1','C(k)-C(h)+goal'),
    ('16*h*(h-1-C(n-1))','16*h*(h-goal-C(n-1))+1'),
    ('hi = min(n*D,','hi = min(n*D+1,'),
    ('mass+tail >=','mass+tail >'),
    ('q*((h+n)*D-q)-1','q*((h+n)*D-q)'),
    ('budget = n*D-r','budget = n*D-r+1'),
    ('>= (h-1)*n*D','> (h-1)*n*D'),
    ('4*z <= 5*w*D*D','7*z <= 8*w*D*D'),
    ('>= P*(k+1)','> P*(k+1)')]
for old,new in edits:
    assert src.count(old)==1,old
    src=src.replace(old,new)
exec(src)
G={k:max([1]+[2*C(h)+h*t-C(k) for d,h,t in TABLE.get(k,[])
              if (15*h+7*t)**2<105*(k+1)**2]) for k in range(12,26)}
total=records=0
for p in range(9,26):
    goal=min(G[k]+1+k-p for k in range(max(12,p),26))
    alive=0
    for h in range(2,p+1):
        cells,cases=patterns(p,h,goal)
        total+=cells
        records+=len(cases)
        for j,H,R in cases:
            g=j+goal-1
            E=[(i,l,w) for i,row in enumerate(H)
               for l,w in enumerate(row,i+1) if w]
            E.extend((i,l,w-1) for l,row in enumerate(R,h)
                     for i,w in enumerate(row) if w)
            assert C(h)+sum(w+(l>=h) for i,l,w in E)==C(p)+g
            n=h+len(R)
            if excluded(p,h,n,E):
                continue
            alive+=1
            assert p<12 or g<=G[p],(p,h,g,H,R)
            z=max(1,p-h-g+1)
            assert g<=2*(p-h)
            assert all(excluded(p,h,n,E,I) for I in parts(z,z,h))
    print(p,goal,alive,flush=True)
print(total,records)
~~~
